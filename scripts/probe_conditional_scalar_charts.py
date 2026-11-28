"""LP-first scalar graph synthesis on actual, source-bound parent care.

No positivity is imposed on unreachable input combinations. A positive is
ONLY a conditional cell until the complete parent zero set and its integer
gap are independently proved and native COPY/decoder composition is replayed.
"""
from pathlib import Path
from itertools import combinations
from math import gcd, lcm
from fractions import Fraction
import argparse
import hashlib
import json
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features, common_denominator_candidates
from scripts.probe_conditioned_parent_quadratic_lift import (
    verify_integer_farkas, reconstruct_circuit_farkas)
from scripts.search_all_retained_count import published_teacher_forms


def graph_matrix(inputs, target, *, whole_cube=False):
    inputs = np.asarray(inputs, dtype=np.int64)
    target = np.asarray(target, dtype=np.int64)
    if (inputs.ndim != 2 or not 1 <= inputs.shape[1] <= 44
            or len(inputs) > 4096 or target.shape != (len(inputs),)
            or np.any((inputs != 0) & (inputs != 1))
            or np.any((target != 0) & (target != 1))):
        raise ValueError('bounded Boolean care and deterministic scalar labels required')
    n = inputs.shape[1]
    words = inputs @ np.asarray([1 << j for j in range(n)], dtype=np.int64)
    if whole_cube:
        if n > 12:
            raise ValueError('full primitive cube limited to twelve inputs')
        _, matrix = features(np.arange(1 << (n + 1), dtype=np.uint64), n + 1)
        good = words + (target << n)
        bad = words + ((1 - target) << n)
    else:
        expanded = np.repeat(words, 2) + np.tile([0, 1 << n], len(words))
        _, matrix = features(expanded.astype(np.uint64), n + 1)
        good = 2 * np.arange(len(words)) + target
        bad = 2 * np.arange(len(words)) + 1 - target
    rhs = np.zeros(len(matrix), dtype=np.int64)
    rhs[bad] = 1
    return matrix, good, bad, rhs


def exact_graph(q, matrix, good, bad):
    if any(type(v) is not int for v in q) or len(q) != matrix.shape[1]:
        return False
    if sum(map(abs, q)) >= 1 << 60:
        return False
    energy = matrix.astype(np.int64) @ np.asarray(q, dtype=np.int64)
    return bool(np.all(energy >= 0) and np.all(energy[good] == 0)
                and np.all(energy[bad] >= 1))


def conditional_lower_bound(q):
    """Every Boolean monomial is in[0,1], including the constant monomial."""
    if any(type(v) is not int for v in q):
        raise ValueError('integer coefficients required')
    return sum(min(0, v) for v in q)


def compact_farkas(matrix, rhs, inequality_count, ray):
    """Recover exact contradiction on the nonzero numerical dual support.

Large rational kernels are not sent to SymPy: failure to reconstruct means
numerical infeasibility only, never an exact exclusion.
"""
    ray = np.asarray(ray, dtype=float)
    support = np.flatnonzero(abs(ray) > 1e-8)
    if not len(support):
        return None
    small = np.asarray(matrix[support], dtype=np.int64)
    bounds = np.asarray(rhs[support], dtype=np.int64)
    number_ge = int(np.sum(support < inequality_count))
    values = ray[support] / np.max(abs(ray[support]))
    proposals = [tuple(map(int, np.rint(values * d))) for d in range(1, 129)]
    for limit in (128, 1024, 65536):
        fractions = [Fraction(float(v)).limit_denominator(limit) for v in values]
        denominator = lcm(*(v.denominator for v in fractions))
        if denominator.bit_length() <= 200:
            proposals.append(tuple(v.numerator * (denominator // v.denominator) for v in fractions))
    for proposal in proposals:
        if any(w > 0 for w in proposal[:number_ge]) or not any(proposal):
            continue
        safe = sum(map(abs, proposal)) * max(1, int(np.max(abs(small)))) < 1 << 60
        if safe:
            integers = np.asarray(proposal, dtype=np.int64)
            if np.any(integers @ small) or sum(w * int(b) for w, b in zip(proposal, bounds)) >= 0:
                continue
        if verify_integer_farkas(small, bounds, number_ge, proposal):
            divisor = gcd(*proposal)
            return dict(weights=[[int(support[i]), int(w // divisor)]
                                 for i, w in enumerate(proposal) if w],
                        exact_right_hand_sum=sum(w * int(b) for w, b in zip(proposal, bounds)) // divisor,
                        every_coefficient_annihilated_exactly=True)
    # A sparse dual may annihilate hundreds of dependent monomial columns.
    # Select Q-independent columns using modular elimination,then VERIFY
    # the recovered integer relation on EVERY original column. A bad prime
    # can only lose a reconstruction,never manufacture a certificate.
    reduced = small
    if len(small) <= 225 and small.shape[1] > 211:
        prime = 1000003; basis = {}; columns = []
        for j in range(small.shape[1]):
            vector = small[:, j] % prime
            for pivot, row in sorted(basis.items()):
                if vector[pivot]:
                    vector = (vector - int(vector[pivot]) * row) % prime
            nonzero = np.flatnonzero(vector)
            if len(nonzero):
                pivot = int(nonzero[0]); vector = vector * pow(int(vector[pivot]), -1, prime) % prime
                basis[pivot] = vector; columns.append(j)
        reduced = small[:, columns]
    repaired = reconstruct_circuit_farkas(reduced, bounds, number_ge, values)
    if repaired:
        full_weights = [0] * len(small)
        for i, w in repaired['weights']:
            full_weights[i] = w
        if not verify_integer_farkas(small, bounds, number_ge, full_weights):
            repaired = None
    if repaired:
        repaired['weights'] = [[int(support[i]), int(v)] for i, v in repaired['weights']]
    return repaired


def solve_graph(env, inputs, target, seconds, *, whole_cube=False, objective='feasibility'):
    import gurobipy as gp
    started = time.monotonic()
    matrix, good, bad, rhs = graph_matrix(inputs, target, whole_cube=whole_cube)
    equality = matrix[good].sum(axis=0, dtype=np.int64)
    with gp.Model('conditional_scalar_quadratic_graph', env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = 1
        model.Params.SoftMemLimit = 1.5
        model.Params.Method = 1
        model.Params.FeasibilityTol = 1e-9
        model.Params.DualReductions = 0
        model.Params.InfUnbdInfo = 1
        model.Params.TimeLimit = max(.01, seconds)
        q = model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
        inequalities = model.addConstr(matrix.astype(float) @ q >= rhs)
        zero_sum = model.addConstr(equality.astype(float) @ q == 0)
        if objective == 'feasibility':
            model.setObjective(0)
        elif objective == 'maxQ':
            radius = model.addVar(lb=0)
            model.addConstr(q <= radius); model.addConstr(q >= -radius)
            model.setObjective(radius)
        elif objective == 'negative_sum':
            negative = model.addMVar(matrix.shape[1], lb=0)
            model.addConstr(negative >= -q)
            model.setObjective(negative.sum())
        else:
            raise ValueError('reviewed scalar LP objective required')
        model.optimize()
        record = dict(LP_status=int(model.Status), variables=matrix.shape[1],
                      input_bits=inputs.shape[1], care_rows=len(inputs),
                      LP_seconds=float(model.Runtime), full_primitive_cube_nonnegative=whole_cube,
                      coefficient_objective=objective)
        if model.Status == gp.GRB.INFEASIBLE:
            constraints = np.vstack([matrix, equality])
            bounds = np.r_[rhs, 0]
            ray = np.r_[np.asarray(inequalities.FarkasDual), float(zero_sum.FarkasDual)]
            proof = compact_farkas(constraints, bounds, len(matrix), ray)
            record.update(status='exact_conditional_graph_infeasible' if proof else
                          'numerically_infeasible_NOT_exact', farkas=proof)
            if proof is None:
                record['unreconstructed_numeric_dual'] = [[int(i), float(ray[i])]
                    for i in np.flatnonzero(abs(ray) > 1e-8)]
        elif model.SolCount:
            record['status'] = 'numeric_conditional_graph_requires_integer_recovery'
            record['numeric_coefficients'] = list(map(float, q.X))
            record['numeric_maxQ'] = float(np.max(abs(q.X)))
            for candidate in common_denominator_candidates(q.X, matrix[good], maximum=10**8,
                                                          denominator_limit=256):
                candidate = tuple(map(int, candidate))
                if exact_graph(candidate, matrix, good, bad):
                    lower = conditional_lower_bound(candidate)
                    record.update(status='integer_conditional_scalar_graph_REQUIRES_native_proof',
                                  coefficients=list(candidate),
                                  global_Boolean_energy_lower_bound=lower,
                                  sufficient_gap_one_parent_multiplier=1-lower,
                                  coefficient_max=max(map(abs, candidate)),
                                  nonzero_coefficients=sum(v != 0 for v in candidate))
                    break
        else:
            record['status'] = 'conditional_graph_unresolved_NOT_infeasibility'
    record['total_graph_seconds'] = time.monotonic() - started
    return record


def run(source, carry, separators, output, *, seconds=110, retained=False,
        objective='feasibility', maximum_candidates=1, resume=None):
    import gurobipy as gp
    started = time.monotonic()
    if not 1 <= seconds <= 150 or output.exists() or not 1 <= maximum_candidates <= 46:
        raise ValueError('fresh bounded conditional chart portfolio required')
    with np.load(source, allow_pickle=False) as data:
        A = data['A']; old = data['old']; teacher = data['teacher_forms']
        meta = json.loads(str(data['metadata']))
    source_hash = hashlib.sha256(source.read_bytes()).hexdigest()
    carry_hash = hashlib.sha256(carry.read_bytes()).hexdigest()
    prior = json.loads(separators.read_text()); known = json.loads(carry.read_text())
    if (prior['source_problem_sha256'] != source_hash or prior['carry_sha256'] != carry_hash
            or meta['carry_sha256'] != carry_hash
            or not np.array_equal(published_teacher_forms(known, A.shape[1]), teacher)
            or not np.array_equal(A @ teacher.T // 2, old)):
        raise ValueError('source care, teacher, or separated targets differ')
    candidates = sorted((q for q in prior['queries'] if q.get('exact_separator')),
                        key=lambda q: (len(q['support']), q['pair'], q['phase_mask']))
    result = dict(format='cryptoqubo.conditional-scalar-chart-portfolio.v1',
                  status='conditional_chart_portfolio_unfinished_NOT_infeasibility',
                  source_problem_sha256=source_hash, carry_sha256=carry_hash,
                  separator_portfolio_sha256=hashlib.sha256(separators.read_bytes()).hexdigest(),
                  retained_current_outputs_are_inputs=retained,
                  global_primitive_positivity_NOT_required=True,
                  complete_parent_zero_set_NOT_yet_proved_here=True,
                  public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False,
                  queries=[])
    seen = set()
    if resume:
        previous = json.loads(resume.read_text())
        for key in ('source_problem_sha256', 'carry_sha256', 'separator_portfolio_sha256',
                    'retained_current_outputs_are_inputs'):
            if previous[key] != result[key]:
                raise ValueError('resume belongs to another conditional portfolio')
        if any(q.get('coefficient_objective', 'feasibility') != objective for q in previous['queries']):
            raise ValueError('resume uses another coefficient objective')
        result['queries'] = previous['queries']
        seen = {(tuple(q['pair']), q['phase_mask']) for q in result['queries']}
        if len(seen) != len(result['queries']):
            raise ValueError('duplicate prior targets')
        result['resumed_from_sha256'] = hashlib.sha256(resume.read_bytes()).hexdigest()
    deadline = started + seconds
    found_count = sum(bool(q.get('coefficients')) for q in result['queries'])
    if found_count:
        result['status'] = 'integer_conditional_chart_REQUIRES_native_compilation'
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for query in candidates:
            if time.monotonic() >= deadline:
                break
            pair = query['pair']; mask = query['phase_mask']
            if (tuple(pair), mask) in seen:
                continue
            phase = np.asarray([mask >> j & 1 for j in range(A.shape[1])], dtype=np.int64)
            target = np.bitwise_xor.reduce(old[:, pair], axis=1) ^ (A @ phase % 2)
            separator = np.asarray(query['exact_separator'], dtype=np.int64)
            if not np.all((A @ separator) * (1 - 2 * target) >= 1):
                raise ValueError('submitted threshold separator failed exact replay')
            kept = [j for j in range(old.shape[1]) if j not in pair] if retained else []
            inputs = np.column_stack([A[:, 1:], old[:, kept]]) if kept else A[:, 1:]
            record = solve_graph(env, inputs, target, min(8, max(.01, deadline-time.monotonic())),
                                 objective=objective)
            record.update(pair=pair, phase_mask=mask, retained_input_axes=kept)
            result['queries'].append(record)
            result['seconds'] = time.monotonic() - started
            atomic_json(output, result)
            if record.get('coefficients'):
                result['status'] = 'integer_conditional_chart_REQUIRES_native_compilation'
                found_count += 1
                if found_count >= maximum_candidates:
                    break
    if len(result['queries']) == len(candidates) and 'REQUIRES' not in result['status']:
        result['status'] = 'submitted_conditional_chart_portfolio_complete_NOT_all_phases'
    result['seconds'] = time.monotonic() - started
    atomic_json(output, result)
    print({k: result[k] for k in ('status', 'seconds')}, 'queries', len(result['queries']), flush=True)
    return result


def control(output):
    import gurobipy as gp
    from itertools import product
    inputs = np.asarray(list(product((0, 1), repeat=2)), dtype=np.int64)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        positive = solve_graph(env, inputs, inputs[:, 0] * inputs[:, 1], 5)
        negative = solve_graph(env, inputs, inputs[:, 0] ^ inputs[:, 1], 5)
        primitive = solve_graph(env, inputs, inputs[:, 0] * inputs[:, 1], 5, whole_cube=True)
        optimized = [solve_graph(env, inputs, inputs[:, 0] * inputs[:, 1], 5, objective=objective)
                     for objective in ('maxQ', 'negative_sum')]
    if (not positive.get('coefficients') or not primitive.get('coefficients')
            or not negative.get('farkas') or not all(q.get('coefficients') for q in optimized)):
        raise ValueError('AND-positive/XOR-negative primitive and conditional controls failed')
    result = dict(status='conditional_AND_and_XOR_controls_exactly_verified',
                  positive=positive, negative=negative, primitive=primitive, optimized=optimized)
    atomic_json(output, result)
    print(result['status'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'carry', 'separators'):
        parser.add_argument('--' + name, type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=110)
    parser.add_argument('--retained', action='store_true')
    parser.add_argument('--objective', choices=('feasibility', 'maxQ', 'negative_sum'), default='feasibility')
    parser.add_argument('--maximum-candidates', type=int, default=1)
    parser.add_argument('--resume', type=Path)
    parser.add_argument('--control', action='store_true')
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        if not all((args.source, args.carry, args.separators)):
            parser.error('source, carry, and separators are required outside control mode')
        run(args.source, args.carry, args.separators, args.output,
            seconds=args.seconds, retained=args.retained, objective=args.objective,
            maximum_candidates=args.maximum_candidates, resume=args.resume)
