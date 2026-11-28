"""Collectively retire count states and refit the affine inverse observable.

Constants are interventions, NOT assumptions that a former gate is constant.
Its root is deleted; descendants are rebuilt. Both the new readout identity
and a new complete nonnegative count program must be proved. A full-rank
Z/(2**r) module test replaces coefficient ILPs in this restricted scout.
Rank-deficient modules are explicitly deferred, never truncated or refuted.
"""
import numpy as np
from compiler.affine_count_circuit import (CountBuilder, expression, add, scale,
    value, verify, prune_unused)
from compiler.boolean_readout_module import BooleanReadoutModule
from sat_qubo.shared_inverse_leaf import metrics
from sat_qubo.modular_cache import _zero_auxiliary_terms


def rebuild(source, forced):
    program = source['affine_count_dag']; k = program['free_inputs']
    outputs = {i for gate in program['gates'] for i in gate['carry_axes']}
    if (not set(forced) <= outputs or any(type(v) is not int or v not in (0, 1) for v in forced.values())
            or any(len(g['carry_axes']) != 1 for g in program['gates'])):
        raise ValueError('bounded Boolean single-carry interventions required')
    builder = CountBuilder(k); words = np.arange(1 << k, dtype=np.uint64)
    wires = {i: expression(0, [(i, 1)]) for i in range(k)}
    for gate in program['gates']:
        axis = gate['carry_axes'][0]
        if axis in forced:
            wires[axis] = expression(forced[axis]); continue
        incoming = [add(expression(p['constant']), *(scale(wires[i], v) for i, v in p['terms']))
            for p in gate['inputs']]
        total = np.zeros(len(words), dtype=np.int64)
        for p in incoming:
            bits = np.full(len(words), p['constant'], dtype=np.int64)
            for i, v in p['terms']:
                bits += ((words >> i) & 1).astype(np.int64) * v
            if np.any((bits != 0) & (bits != 1)):
                return None
            total += bits
        carry = total // 2
        if np.all(carry == carry[0]):
            wires[axis] = expression(int(carry[0])); continue
        _, states = builder.count(incoming)
        wires[axis] = states[0]
        words |= carry.astype(np.uint64) << states[0]['terms'][0][0]
    return builder, wires, words


def trial(source, forced, *, return_context=False):
    rebuilt = rebuild(source, forced)
    if rebuilt is None:
        return dict(status='virtual_Boolean_domain_changed', candidate=None)
    builder, wires, words = rebuilt; n = builder.width; m = source['modulus']
    matrix = np.column_stack((np.ones(len(words), dtype=np.int64),
        ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)))
    right = add(expression(source['right_offset']),
        *(scale(wires[i], v) for i, v in enumerate(source['right_weights']) if v))
    y = np.full(len(words), right['constant'], dtype=np.int64)
    for i, v in right['terms']:
        y += matrix[:, i + 1] * v
    y %= m
    if len(set(map(int, y))) != m // 2 or any(not int(v) & 1 for v in y):
        return dict(status='intervention_loses_binary_unit_input', candidate=None)
    target = np.asarray([pow(int(v), -1, m) for v in y], dtype=np.int64)
    try:
        module = BooleanReadoutModule(words, n, m)
    except ValueError as error:
        if 'not full column rank modulo two' not in str(error):
            raise
        return dict(status='rank_deficient_integer_module_deferred', candidate=None)
    coefficients = module.coefficients(target)
    residual = module.residual(target)
    if np.any(residual):
        bits = min((int(v) & -int(v)).bit_length() - 1 for v in residual if v)
        row = dict(status='exact_refit_not_in_this_fixed_module', represented_low_bits=bits, candidate=None,
            rebuilt_variables=n)
        if return_context:
            row['_context'] = dict(builder=builder, wires=wires, words=words,
                module=module, target=target, right=right, residual=residual)
        return row
    return make_point(source, builder, right, coefficients, forced)


def make_point(source, builder, right, coefficients, forced):
    """Rebuild the entire polynomial and verify a fitted inverse readout."""
    n = builder.width; m = source['modulus']
    if len(coefficients) != n + 1:
        raise ValueError('one affine decoder coefficient per actual physical state required')
    rw = [0] * n
    for i, v in right['terms']:
        rw[i] = v % m
    point = dict(modulus=m, target=1, variables=n, coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program(), left_offset=coefficients[0],
        left_weights=list(coefficients[1:]), right_offset=right['constant'] % m, right_weights=rw,
        source_variables=source['variables'], interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False, construction='count_state_intervention_and_exact_affine_observable_refit',
        uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], rw))
    point = prune_unused(point)
    null = [i for i, (a, b) in enumerate(zip(point['left_weights'], point['right_weights'])) if not a and not b]
    if null:
        _, linear, pairs = _zero_auxiliary_terms(point['coefficients'], point['variables'])
        free_half = [i for i in range(point['affine_count_dag']['free_inputs'])
            if point['left_weights'][i] == point['right_weights'][i] == m // 2 and not linear[i]
            and not any(v for (a, b), v in pairs.items() if i in (a, b))]
        if not free_half:
            return dict(status='refit_has_unabsorbed_hidden_auxiliary', candidate=None)
        for i in null:
            point['left_weights'][i] = point['right_weights'][i] = m // 2
    point.update(auxiliary_bits=0, retired_source_count_bits=sorted(forced.items()))
    point['verification'] = verify(point)
    point['metrics'] = metrics(point)
    return dict(status='exact_retired_count_program_verified', candidate=point)
