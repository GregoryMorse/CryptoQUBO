"""Exact lower-width specialization with Boolean state hashing.

Fix high digits of a signed binary input decoder, reduce both readouts, and
rebuild a smaller count DAG. Constant/equal/complement states are eliminated
on the complete restricted input domain. This profiles real state growth;
a finite profile alone is not an asymptotic recurrence.
"""
import copy
from compiler.affine_count_circuit import CountBuilder, expression, add, scale, value, verify, prune_unused
from sat_qubo.shared_inverse_leaf import binary_unit_decoder_ports, metrics


def specialize(source, modulus):
    source_proof = verify(source)
    m = source['modulus']; program = source['affine_count_dag']
    if not 4 <= modulus <= m or modulus & (modulus - 1) or m % modulus:
        raise ValueError('a dyadic submodulus of the source is required')
    width = modulus.bit_length() - 1
    ports = binary_unit_decoder_ports(source, 'right')
    if set(i for _, i, _ in ports) != set(range(program['free_inputs'])):
        raise ValueError('source must have exactly its free inputs as a signed binary right decoder')
    fixed = {i: int(negative) for j, i, negative in ports if j >= width}
    remaining = [i for i in range(program['free_inputs']) if i not in fixed]
    builder = CountBuilder(len(remaining)); rows = list(range(1 << len(remaining)))
    mask = (1 << len(rows)) - 1
    wires = {i: expression(v) for i, v in fixed.items()}
    wires.update({i: expression(0, [(j, 1)]) for j, i in enumerate(remaining)})
    known = {0: expression(0), mask: expression(1)}
    for j in range(len(remaining)):
        col = sum(((raw >> j) & 1) << raw for raw in range(len(rows)))
        known[col] = expression(0, [(j, 1)])
        known[col ^ mask] = expression(1, [(j, -1)])
    retained_source = []; merged_source = []
    for gate in program['gates']:
        if len(gate['carry_axes']) != 1:
            raise ValueError('finite single-carry specialization required')
        incoming = [add(expression(p['constant']), *(scale(wires[i], v) for i, v in p['terms']))
            for p in gate['inputs']]
        outputs = []
        for word in rows:
            bits = [value(p, word) for p in incoming]
            if any(v not in (0, 1) for v in bits):
                raise ValueError('specialized virtual input lost Boolean semantics')
            outputs.append(sum(bits) // 2)
        if any(v not in (0, 1) for v in outputs):
            raise ValueError('multi-bit count specialization needs a different lowering')
        col = sum(v << j for j, v in enumerate(outputs)); source_axis = gate['carry_axes'][0]
        if col in known:
            wires[source_axis] = known[col]
            merged_source.append(source_axis)
        else:
            _, carry = builder.count(incoming)
            signal = carry[0]; axis = signal['terms'][0][0]
            rows = [word | (bit << axis) for word, bit in zip(rows, outputs)]
            wires[source_axis] = signal; known[col] = signal
            known[col ^ mask] = add(expression(1), scale(signal, -1))
            retained_source.append(source_axis)
    point = dict(modulus=modulus, target=1, variables=builder.width,
        coefficients=builder.coefficients(), affine_count_dag=builder.proof_program(),
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        source_variables=source['variables'], construction='signed_binary_count_DAG_specialization',
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    for side in ('left', 'right'):
        decoder = add(expression(source[side + '_offset']),
            *(scale(wires[i], v) for i, v in enumerate(source[side + '_weights']) if v))
        weights = [0] * builder.width
        for i, v in decoder['terms']:
            weights[i] = v % modulus
        point[side + '_offset'] = decoder['constant'] % modulus
        point[side + '_weights'] = weights
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], point['right_weights']))
    point = prune_unused(point)
    point['verification'] = verify(point)
    point['metrics'] = metrics(point)
    point['specialization'] = dict(source_modulus=m, fixed_free_input_bits=fixed,
        retained_source_carry_axes=retained_source, merged_source_carry_axes=merged_source,
        source_unit_pairs_replayed=source_proof['unit_pairs'])
    return point
