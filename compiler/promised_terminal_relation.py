"""Collapse two terminal half-weight states using a local promised relation.

Only the combined parity of their outputs reaches the decoder. Synthesize
one new output against reachable input/context tuples, but require the cell
energy NONNEGATIVE on the entire local Boolean cube. Unseen tuples are not
silently asserted unreachable in the energy proof. Rationalized candidates
are checked with exact integers, then the whole leaf is independently
audited by its complete native core and high-unit orbit before promotion.
"""
import itertools
import math
from fractions import Fraction
import numpy as np
from compiler.affine_count_circuit import expression, add, scale, verify
from compiler.count_state_retirement import rebuild
from compiler.free_high_orbit_proof import verify as verify_native
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (restrict_coefficients, binary_unit_decoder_ports,
    inverse_leaf_fingerprint, metrics)
from scripts.polish_streaming_fixed_leaf import features


def complement_obstruction(inputs, care):
    """Exact four-context contradiction for a functional quadratic output.

    E(x,1)-E(x,0)=L(x) is affine. L(x)+L(~x) has the SAME
    value on every complementary input pair. A pair labeled00 forces
    this sum >=2; a pair labeled11 forces it <=-2. These four reachable
    wrong-output gap constraints contradict each other, for ANY coefficients.
    This is only a fixed-input-cut one-output relation obstruction.
    """
    mask = (1 << inputs) - 1
    zero = next((w for w, v in care.items() if v == 0 and care.get(w ^ mask) == 0), None)
    one = next((w for w, v in care.items() if v == 1 and care.get(w ^ mask) == 1), None)
    if zero is None or one is None:
        return None
    return dict(format='cryptoqubo.quadratic-output-complement-contradiction.v1',
        input_variables=inputs, zero_labeled_pair=[zero, zero ^ mask],
        one_labeled_pair=[one, one ^ mask], identical_affine_pair_sum_lower_bound=2,
        identical_affine_pair_sum_upper_bound=-2,
        scope='fixed_cut_single_output_quadratic_relation_no_auxiliaries')


def verify_complement_obstruction(inputs, care, proof):
    if proof != complement_obstruction(inputs, care) or proof is None:
        raise ValueError('exact complementary-context contradiction changed')
    return True


def local_cell(inputs, care, *, seconds=2):
    """Floating LP proposes only; every positive is a complete integer proof."""
    if not 1 <= inputs <= 10 or not care or any(type(w) is not int or w < 0 or w >= 1 << inputs
            or type(v) is not int or v not in (0, 1) for w, v in care.items()):
        raise ValueError('bounded exact local Boolean care relation required')
    obstruction = complement_obstruction(inputs, care)
    if obstruction is not None:
        verify_complement_obstruction(inputs, care, obstruction)
        return dict(status='exact_complement_pair_quadratic_output_obstruction',
            candidate=None, exact_certificate=obstruction)
    n = inputs + 1; _, F = features(np.arange(1 << n, dtype=np.uint64), n); F = F.astype(np.int64)
    good = [w | (v << inputs) for w, v in care.items()]
    bad = [w | ((1 - v) << inputs) for w, v in care.items()]
    if len(set(care.values())) == 1:
        bit = next(iter(care.values())); q = [0] * F.shape[1]
        q[inputs] = 1 - 2 * bit; q[-1] = bit
        solver = 'exact_constant_relation'
    else:
        from scipy.optimize import linprog
        d = F.shape[1]
        # Positive energy on WRONG reachable outputs; nonnegative on ALL
        # local inputs/outputs, including every unseen context tuple.
        A = np.vstack((np.column_stack((-F, np.zeros(len(F)))),
            np.column_stack((-F[bad], np.zeros(len(bad)))),
            np.column_stack((np.eye(d), -np.ones(d))),
            np.column_stack((-np.eye(d), -np.ones(d)))))
        b = np.concatenate((np.zeros(len(F)), -np.ones(len(bad)), np.zeros(2 * d)))
        result = linprog([*([0] * d), 1], A_ub=A, b_ub=b,
            A_eq=np.column_stack((F[good], np.zeros(len(good)))), b_eq=np.zeros(len(good)),
            bounds=[(None, None)] * d + [(0, None)], method='highs',
            options={'time_limit': seconds, 'threads': 1})
        if not result.success:
            return dict(status='LP_screen_no_positive_NOT_exact_UNSAT', solver_status=int(result.status), candidate=None)
        q = None
        for limit in (128, 4096, 65536):
            rational = [Fraction(float(v)).limit_denominator(limit) for v in result.x[:d]]
            denominator = math.lcm(*(v.denominator for v in rational))
            if denominator.bit_length() > 40:
                continue
            integers = [int(v * denominator) for v in rational]
            divisor = math.gcd(*integers)
            if divisor:
                integers = [v // divisor for v in integers]
            if sum(map(abs, integers)) >= 2**40:
                continue
            energy = F @ np.asarray(integers, dtype=np.int64)
            if np.all(energy >= 0) and np.all(energy[good] == 0) and np.all(energy[bad] >= 1):
                q = integers; break
        if q is None:
            return dict(status='LP_candidate_failed_exact_integer_recovery', candidate=None)
        solver = 'LP_proposal_then_exact_integer_cube_verification'
    energy = F @ np.asarray(q, dtype=np.int64)
    if not np.all(energy >= 0) or np.any(energy[good]) or not np.all(energy[bad] >= 1):
        raise ValueError('exact full local nonnegativity and reachable relation check failed')
    return dict(status='exact_promised_local_relation_verified', candidate=dict(
        variables=n, coefficients=list(q), inputs=inputs, care=sorted(care.items()),
        all_local_assignments_checked=1 << n, wrong_reachable_gap=int(min(energy[bad])),
        maxQ=max(map(abs, q)), global_local_nonnegativity_proved=True,
        unseen_context_tuples_not_constrained_to_a_fabricated_function=True, proposal_method=solver))


def terminal_pairs(source):
    return terminal_groups(source, 2)


def terminal_groups(source, size):
    if size not in (2, 3, 4):
        raise ValueError('finite two-to-four terminal observable group required')
    program = source['affine_count_dag']; m = source['modulus']
    used = {i for gate in program['gates'] for part in gate['inputs'] for i, _ in part['terms']}
    eligible = [g['carry_axes'][0] for g in program['gates'] if len(g['carry_axes']) == 1
        and len(g['inputs']) == 3 and g['carry_axes'][0] not in used
        and source['left_weights'][g['carry_axes'][0]] == m // 2
        and source['right_weights'][g['carry_axes'][0]] == 0]
    return list(itertools.combinations(eligible, size))


def context(source, pair):
    if tuple(pair) not in terminal_groups(source, len(pair)):
        raise ValueError('terminal half-weight majority state group required')
    builder, wires, words = rebuild(source, dict.fromkeys(pair, 0))
    m = source['modulus']; selected = [g for g in source['affine_count_dag']['gates'] if g['carry_axes'][0] in pair]
    incoming = [[add(expression(p['constant']), *(scale(wires[i], v) for i, v in p['terms']))
        for p in gate['inputs']] for gate in selected]
    parity = np.zeros(len(words), dtype=np.int64)
    axes = set()
    for parts in incoming:
        total = np.zeros(len(words), dtype=np.int64)
        for part in parts:
            bits = np.full(len(words), part['constant'], dtype=np.int64)
            for i, v in part['terms']:
                bits += ((words >> i) & 1).astype(np.int64) * v; axes.add(i)
            if np.any((bits != 0) & (bits != 1)):
                raise ValueError('promised relation input is not Boolean on the prefix chart')
            total += bits
        parity ^= total // 2
    high = []
    for j, axis, _ in binary_unit_decoder_ports(source, 'right'):
        if j >= m.bit_length() - 4:
            part = wires[axis]
            if len(part['terms']) != 1:
                raise ValueError('free high binary source port was not transported literally')
            high.append(part['terms'][0][0])
    return dict(builder=builder, wires=wires, words=words, parity=parity,
        base_axes=sorted(axes), high_axes=sorted(high), source_pair=list(pair))


def care_for(case, axes, output_gauge=0):
    if type(output_gauge) is not int or not 0 <= output_gauge < 1 << len(axes):
        raise ValueError('bounded affine output parity gauge required')
    patterns = np.zeros(len(case['words']), dtype=np.uint64)
    for j, axis in enumerate(axes):
        patterns |= ((case['words'] >> axis) & 1) << j
    care = {}
    for raw, value in zip(patterns, case['parity']):
        raw = int(raw); value = int(value) ^ ((int(raw) & output_gauge).bit_count() & 1)
        if raw in care and care[raw] != value:
            raise ValueError('context cut does not determine the promised parity')
        care[raw] = value
    return care


def construct(source, case, axes, cell):
    """Source-bound polynomial composition; fresh global audit is compulsory."""
    body = case['builder']; old = body.width; n = old + 1; m = source['modulus']
    c, linear, pairs = _zero_auxiliary_terms(body.coefficients(), old)
    q = list(_zero_auxiliary_vector(c, [*linear, 0], pairs))
    local = restrict_coefficients(cell['coefficients'], [(i, 0, 1) for i in [*axes, old]], n)
    q = [a + b for a, b in zip(q, local)]
    point = dict(modulus=m, target=1, variables=n, auxiliary_bits=0, coefficients=q,
        source_variables=source['variables'], interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False, uniform_linear_recurrence_proved=False,
        global_minimality_proved=False, construction='terminal_half_states_to_one_promised_relation_cell',
        source_parent_fingerprint=inverse_leaf_fingerprint(source),
        source_terminal_pair=case['source_pair'], local_cell_axes=axes,
        source_terminal_group=case['source_pair'],
        promised_relation_cell=cell, source_count_prefix_program=body.proof_program(),
        free_high_orbit=dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=case['high_axes']))
    for side in ('left', 'right'):
        part = add(expression(source[side + '_offset']),
            *(scale(case['wires'][i], v) for i, v in enumerate(source[side + '_weights']) if v))
        weights = [0] * n
        for i, v in part['terms']:
            weights[i] = v % m
        if side == 'left':
            weights[old] = m // 2
            for j, axis in enumerate(axes):
                if cell.get('output_affine_gauge', 0) >> j & 1:
                    weights[axis] = (weights[axis] + m // 2) % m
        point[side + '_offset'] = part['constant'] % m; point[side + '_weights'] = weights
    null = [i for i, (a, b) in enumerate(zip(point['left_weights'], point['right_weights'])) if not a and not b]
    for i in null:
        point['left_weights'][i] = point['right_weights'][i] = m // 2
    point['absorbed_decoder_null_axes'] = null
    point['metrics'] = metrics(point)
    return point


def audit(source, point, *, deadline=None):
    verify(source)
    if point['source_parent_fingerprint'] != inverse_leaf_fingerprint(source):
        raise ValueError('promised relation source fingerprint changed')
    pair = tuple(point['source_terminal_pair']); case = context(source, pair)
    axes = point['local_cell_axes']; cell = point['promised_relation_cell']
    care = care_for(case, axes, cell.get('output_affine_gauge', 0))
    if sorted(care.items()) != list(map(tuple, cell['care'])):
        raise ValueError('source-bound reachable relation changed')
    n = len(axes) + 1; _, F = features(np.arange(1 << n, dtype=np.uint64), n); F = F.astype(np.int64)
    q = cell['coefficients']
    if len(q) != F.shape[1] or any(type(v) is not int for v in q) or sum(map(abs, q)) >= 2**40:
        raise ValueError('small exact local quadratic required')
    energy = F @ np.asarray(q, dtype=np.int64)
    if np.any(energy < 0) or any(energy[w | (v << len(axes))] != 0
            or energy[w | ((1 - v) << len(axes))] < 1 for w, v in care.items()):
        raise ValueError('local cell is negative or fails a reachable output')
    expected = construct(source, case, axes, cell)
    if inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(point):
        raise ValueError('source-bound whole polynomial or either decoder changed')
    proof = verify_native(point, deadline=deadline)
    return proof
