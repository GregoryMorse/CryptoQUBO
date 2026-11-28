"""Deterministic functional chart recognition with arbitrary-weight mux wires."""
import itertools
from compiler.majority_cell_orientation import extract_circuit
from scripts.derive_dyadic_quadratic_gate_lift import _column
from compiler.affine_count_circuit import CountBuilder, expression, literal
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics


def recognize(source):
    # This validates the complete supplied chart and decoder bijection, but
    # does NOT purport to prove the source energy away from that chart.
    initial = extract_circuit(source, maximum_variables=28)
    zeros = source['verification']['all_zero_words']; n = source['variables']; mask = (1 << len(zeros)) - 1
    columns = [_column(w >> i & 1 for w in zeros) for i in range(n)]
    inputs = initial['input_axes']; known = inputs.copy(); remaining = [i for i in range(n) if i not in known]; operations = []
    # Do not spuriously introduce energy dependence on the three free high
    # input axes of the archived lifted core.
    # Explicit source energy support identifies actual free axes.
    from sat_qubo.modular_cache import _zero_auxiliary_terms
    _, linear, pairs = _zero_auxiliary_terms(source['coefficients'], n)
    free = {i for i in inputs if not linear[i] and not any(v for (a, b), v in pairs.items() if i in (a, b))}
    eligible = [i for i in known if i not in free]
    while remaining:
        found = None
        for output in remaining:
            for triple in itertools.combinations(eligible, 3):
                for phase in range(8):
                    a, b, c = [columns[i] ^ (mask if phase >> j & 1 else 0) for j, i in enumerate(triple)]
                    if (a & b) | (a & c) | (b & c) == columns[output]:
                        found = dict(kind='majority', output=output, inputs=list(triple), phase=phase); break
                if found:
                    break
            if found:
                break
        if found is None:
            for output in remaining:
                target = columns[output]
                for a, d in itertools.combinations(eligible, 2):
                    unequal = columns[a] ^ columns[d]
                    for control_phase in (0, 1):
                        left = unequal if control_phase else mask ^ unequal; right = mask ^ left
                        choices_b = []; choices_c = []
                        for axis in eligible:
                            if axis in (a, d):
                                continue
                            for phase in (0, 1):
                                col = columns[axis] ^ (mask if phase else 0)
                                if col & left == target & left:
                                    choices_b.append((axis, phase))
                                if col & right == target & right:
                                    choices_c.append((axis, phase))
                        pair = next(((b, c) for b in choices_b for c in choices_c if b[0] != c[0]), None)
                        if pair:
                            b, c = pair
                            found = dict(kind='equal_mux', output=output, inputs=[a, d, b[0], c[0]],
                                phase=(control_phase << 1) | (b[1] << 2) | (c[1] << 3)); break
                    if found:
                        break
                if found:
                    break
        if found is None:
            break
        if found['kind'] == 'equal_mux':
            # Expose the two real carry functions BEFORE continuing the
            # recognition scan. They are useful context, not opaque hidden
            # auxiliaries; existing equal/complemented carries are reused.
            for choice in (2, 3):
                triple = [*found['inputs'][:2], found['inputs'][choice]]
                phase = (found['phase'] & 3) | (((found['phase'] >> choice) & 1) << 2)
                a, b, c = [columns[i] ^ (mask if phase >> j & 1 else 0) for j, i in enumerate(triple)]
                truth = (a & b) | (a & c) | (b & c)
                if any(columns[i] in (truth, mask ^ truth) for i in known):
                    continue
                original = next((i for i in remaining if i != found['output'] and columns[i] == truth), None)
                if original is None:
                    output = len(columns); columns.append(truth)
                else:
                    output = original; remaining.remove(original)
                operations.append(dict(kind='majority', output=output, inputs=triple, phase=phase,
                    introduced_by_selector_lowering=True))
                known.append(output); eligible.append(output)
        operations.append(found); known.append(found['output']); eligible.append(found['output']); remaining.remove(found['output'])
    return dict(input_axes=inputs, operations=operations, unresolved_outputs=remaining,
        source_fingerprint=inverse_leaf_fingerprint(source), free_high_axes=sorted(free))


def lower_known(source, recognized):
    """Lower the recognized prefix; unresolved terminal readouts stay explicit."""
    if recognized['source_fingerprint'] != inverse_leaf_fingerprint(source):
        raise ValueError('source-bound mixed majority/mux chart required')
    inputs = recognized['input_axes']; builder = CountBuilder(len(inputs))
    wires = {axis: expression(0, [(j, 1)]) for j, axis in enumerate(inputs)}
    zeros = source['verification']['all_zero_words']; mask = (1 << len(zeros)) - 1
    columns = {i: _column(w >> i & 1 for w in zeros) for i in range(source['variables'])}
    physical_columns = [columns[axis] for axis in inputs]
    cache = {0: expression(0), mask: expression(1)}
    cache.update({columns[axis]: wire for axis, wire in wires.items()})
    def majority(incoming, truth_columns):
        a, b, c = truth_columns; truth = (a & b) | (a & c) | (b & c)
        if truth in cache:
            return cache[truth], truth
        if mask ^ truth in cache:
            return literal(cache[mask ^ truth], 1), truth
        result = builder.majority(incoming); cache[truth] = result; physical_columns.append(truth)
        return result, truth
    for op in recognized['operations']:
        incoming = [literal(wires[i], op['phase'] >> j & 1) for j, i in enumerate(op['inputs'])]
        truth_columns = [columns[i] ^ (mask if op['phase'] >> j & 1 else 0) for j, i in enumerate(op['inputs'])]
        if op['kind'] == 'majority':
            result, truth = majority(incoming, truth_columns)
        else:
            from compiler.affine_count_circuit import add, scale
            a, d, b, c = incoming
            u, _ = majority([a, d, b], truth_columns[:3])
            v, _ = majority([a, d, c], [*truth_columns[:2], truth_columns[3]])
            result = add(b, scale(u, -1), v)
            unequal = truth_columns[0] ^ truth_columns[1]
            truth = (truth_columns[2] & (mask ^ unequal)) | (truth_columns[3] & unequal)
        if op['output'] < source['variables'] and truth != columns[op['output']]:
            raise ValueError('mixed technology operation differs from the complete source chart')
        columns[op['output']] = truth; wires[op['output']] = result
        cache.setdefault(truth, result)
    if len(physical_columns) != builder.width:
        raise AssertionError('structural hashing physical-column accounting mismatch')
    return builder, wires, physical_columns, columns


def compile_chart(source, recognized):
    if recognized['unresolved_outputs']:
        raise ValueError('complete source-bound mixed majority/mux chart required')
    builder, wires, _, _ = lower_known(source, recognized)
    m = source['modulus']; leaf = dict(modulus=m, target=1, variables=builder.width,
        affine_count_dag=builder.proof_program(), coefficients=builder.coefficients(),
        source_variables=source['variables'], source_fingerprint=inverse_leaf_fingerprint(source),
        construction='integer_affine_mixed_majority_equal_mux_root_compiler',
        source_variable_count_meaning='archived shared chart before integer-affine wire lowering',
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    for side in ('left', 'right'):
        offset = source[side + '_offset']; weights = [0] * builder.width
        for old, wire in wires.items():
            if old >= source['variables']:
                continue
            w = source[side + '_weights'][old]; offset += w * wire['constant']
            for axis, value in wire['terms']:
                weights[axis] += w * value
        leaf[side + '_offset'] = offset % m; leaf[side + '_weights'] = [v % m for v in weights]
    absorbed = [i for i, (a, b) in enumerate(zip(leaf['left_weights'], leaf['right_weights'])) if not a and not b]
    if absorbed and m % 2:
        raise ValueError('common half-unit absorption requires even modulus')
    for axis in absorbed:
        leaf['left_weights'][axis] = leaf['right_weights'][axis] = m // 2
    leaf['absorbed_decoder_null_count_bits'] = absorbed; leaf['auxiliary_bits'] = 0
    from compiler.affine_count_circuit import verify
    leaf.update(verification=verify(leaf), metrics=metrics(leaf))
    return leaf
