"""Finite multi-output relation-cell synthesis against the counted COPY cost.

Two focused experiments: lift the known512 digit chart by one top digit, or
replicate one exposed product coordinate of the1024 chart and split its radix
weight. LP feasibility precedes coefficient polish; selectors/hidden auxiliaries
are not introduced. Every positive formula faces exact complete-cube audits.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json, features, common_denominator_candidates
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict, verify_farkas_conflict
from scripts.search_free_orbit_fiber_rechart import copied_quality
from scripts.search_trace_radix_coordinate_cells import coordinate_case


@lru_cache(maxsize=512)
def copied_norm_map(g, k, gauge):
    """Exact affine map to ALL potentially nontrivial COPY/offset coefficients.

    Applies where all source axes have a left port, and only the k inputs,
    sign and three high bits also have a right port. Fixed COPY couplers=-2
    give the additional radius floor2. No COPY, sign or offset cost is omitted.
    """
    if not 3 <= g <= 19 or not 1 <= k < g or not 0 <= gauge < (1 << g):
        raise ValueError('finite counted coefficient map required')
    pairs = list(combinations(range(g), 2)); n = g+len(pairs)+1
    G = np.zeros((n, n), dtype=np.int64)
    base = [(gauge >> i) & 1 for i in range(g)]
    signs = [1-2*b for b in base]
    for i in range(g):
        G[i, i] = signs[i]; G[-1, i] = base[i]
    for col, (i, j) in enumerate(pairs, g):
        G[col, col] = signs[i]*signs[j]
        G[i, col] = signs[i]*base[j]; G[j, col] = signs[j]*base[i]
        G[-1, col] = base[i]*base[j]
    G[-1, -1] = 1
    H = np.zeros((2*g+len(pairs)+2, n), dtype=np.int64)
    H[:g, :g] = np.eye(g, dtype=np.int64)
    H[g, :-1] = 1
    for row, col in enumerate(range(g, n-1), g+1):
        H[row, col] = 1
    first = g+1+len(pairs)
    for i in range(g):
        H[first+i, i] = -2
        for col, pair in enumerate(pairs, g):
            if i in pair:
                H[first+i, col] = -1
    H[-1, -1] = 1
    shift = np.zeros(len(H), dtype=np.int64)
    shift[:k] = 1; shift[g] = 1; shift[-1] = 1
    return H @ G, shift


def assert_counted_geometry(problem, gauge):
    leaf = compile_leaf(problem, gauge, class_q=(0,)*(len(problem['masks'])*(len(problem['masks'])+1)//2+1))
    g, k = len(problem['masks']), problem['k']
    expected_right = set(range(k)) | set(range(g, g+4))
    if (not all(leaf['left_weights']) or
        {i for i, w in enumerate(leaf['right_weights']) if w} != expected_right):
        raise ValueError('coordinate window violates the counted COPY geometry')


def lifted512_case(weight_lifts=(0, 0, 0, 0), affine_lifts=(0, 0, 0, 0, 0)):
    if len(weight_lifts) != 4 or len(affine_lifts) != 5 or any(b not in (0, 1) for b in (*weight_lifts, *affine_lifts)):
        raise ValueError('four radix lifts and five affine top-bit lifts required')
    radix = tuple(w+8*b for w, b in zip((7, 6, 4, 4), weight_lifts))+(8,)
    shifts = tuple((a+8*b) % 16 for a, b in zip((13, 7, 12, 0, 0), affine_lifts))+(0,)
    case = coordinate_case(10, radix, shifts)
    parent = class_problem(10, folded_high=True)
    theta = [(int(v)-(word & 1))//4 % 16 for word, v in enumerate(parent['correction_values'])]
    selected = []; top = []
    for word in range(32):
        inputs = [(word >> j) & 1 for j in range(5)]
        old = [inputs[0]*inputs[1], inputs[0]*inputs[2],
               inputs[1]*inputs[2], inputs[0]*inputs[3]]
        wanted = (theta[word]+sum(a*b for a, b in zip(shifts[:5], inputs))) % 16
        difference = (wanted-sum(a*b for a, b in zip(radix[:4], old))) % 16
        if difference not in (0, 8):
            raise AssertionError('parent512 graph is not a valid low-digit lift')
        z = difference//8; top.append(z)
        row = word | sum(v << (5+i) for i, v in enumerate((*old, z)))
        if row not in case['groups'][word]:
            raise AssertionError('lifted parent witness escaped its valid fibre')
        selected.append(row)
    anf = list(top)
    for j in range(5):
        for word in range(32):
            if word >> j & 1:
                anf[word] ^= anf[word ^ (1 << j)]
    case.update(selected=np.asarray(selected, dtype=np.int64),
                family='known512_one_digit_lift', weight_lifts=weight_lifts,
                affine_lifts=affine_lifts, top_state_ANF=[i for i, a in enumerate(anf) if a])
    return case


def replicated_product_case(index, exponent=10):
    if exponent not in (10, 11):
        raise ValueError('replicated-window experiment is finite at1024/2048')
    parent = class_problem(exponent, folded_high=True)
    modulus = 1 << exponent
    k = parent['k']; nonlinear = list(range(k, len(parent['masks'])))
    if index not in nonlinear:
        raise ValueError('replicate one active exposed nonlinear product')
    old_weight = parent['trace_weights'][index]
    # Split into two nonzero residues; the new port is an actual radix digit.
    divisor = old_weight & -old_weight
    first = divisor//2 if old_weight == divisor else old_weight-divisor
    second = old_weight-first
    if not 0 < first < modulus or not 0 < second < modulus:
        raise AssertionError('nonzero weight split failed')
    trace = list(parent['trace_weights']); trace[index] = first; trace.append(second)
    masks = (*parent['masks'], parent['masks'][index]); g = len(masks)
    right = (*parent['right_weights'], 0)
    bits, F = features(np.arange(1 << g, dtype=np.uint64), g)
    u = (1+bits.astype(np.int64) @ np.asarray(right)) % modulus
    t = (2+bits.astype(np.int64) @ np.asarray(trace)) % modulus
    valid = (t-u)*u % modulus == 1
    rows = [[int(word & mask == mask) for mask in masks] for word in range(1 << k)]
    selected = np.asarray([sum(v << i for i, v in enumerate(row)) for row in rows], dtype=np.int64)
    if not np.all(valid[selected]):
        raise AssertionError('duplicated arithmetic product lost a unit witness')
    old_q = parent['coefficients']; old_g = g-1
    linear = list(old_q[:old_g])+[1]; linear[index] += 1
    pairs = {pair: int(c) for pair, c in zip(combinations(range(old_g), 2), old_q[old_g:-1]) if c}
    pairs[index, g-1] = -2
    known = tuple(linear)+tuple(pairs.get(pair, 0) for pair in combinations(range(g), 2))+(old_q[-1],)
    energy = F.astype(np.int64) @ np.asarray(known, dtype=np.int64)
    if np.any(energy < 0) or np.any(energy[~valid] < 1) or np.any(energy[selected]):
        raise AssertionError('known nonnegative product/COPY seed failed')
    problem = dict(parent, masks=masks, zero_rows=rows, right_weights=right, trace_weights=tuple(trace), coefficients=known)
    labels = bits[:, :k].astype(np.int64) @ np.asarray([1 << i for i in range(k)])
    groups = [np.flatnonzero(valid & (labels == v)) for v in range(1 << k)]
    return dict(problem=problem, bits=bits, F=F.astype(float), integerF=F.astype(np.int64),
                valid=valid, groups=groups, selected=selected, known_cell_q=known,
                radix=tuple(w//64 for w in trace[k:]),
                shifts=tuple(((16 if i == 0 else 0)-trace[i])//64 % (modulus//64) for i in range(k))+(0,),
                family='one_replicated_product_radix_split', replicated_index=index,
                replicated_mask=parent['masks'][index], weight_split=(first, second))


def solve_window(case, env, deadline, *, maximum_gauges=64, integer_seconds=3, objective='COPY'):
    import gurobipy as gp
    if objective not in ('COPY', 'shared'):
        raise ValueError('explicit COPY or shared coefficient objective required')
    g, k = len(case['problem']['masks']), case['problem']['k']
    matrix = case['integerF']; bounds = (~case['valid']).astype(np.int64)
    chosen = case['selected']; records = []; best = None; proof = None
    # A known seed has already been integer-audited on the ENTIRE cube by
    # replicated_product_case. Do not discard that proof when a huge LP times
    # out. Small masters use every source-zero neighbour and then separate
    # against every original row, keeping learned cuts across all gauges.
    seeded_separation = (g > 13 or case.get('force_seeded_master', False)) and 'known_cell_q' in case
    if seeded_separation:
        seed_energy = matrix @ np.asarray(case['known_cell_q'], dtype=np.int64)
        if np.any(seed_energy < bounds) or np.any(seed_energy[chosen]):
            raise AssertionError('proposed feasible seed is not an integer cube certificate')
        master_rows = set(map(int, chosen))
        master_rows.update(int(w) ^ (1 << j) for w in chosen for j in range(g))
        master_rows.update(map(int, np.random.default_rng(374).choice(len(matrix), min(512, len(matrix)), replace=False)))
        records.append(dict(stage='exact_integer_seed_feasibility', assignments=len(matrix),
                            valid=True, source='independent_full_cube'))
    else:
        master_rows = set(range(len(matrix)))

    def consider(trial, gauge, record):
        nonlocal best
        trial = tuple(map(int, trial))
        energies = matrix @ np.asarray(trial, dtype=np.int64)
        if np.any(energies < bounds) or np.any(energies[chosen]):
            return False
        fixed = dict(case['problem'], zero_rows=case['bits'][chosen].tolist(), coefficients=trial)
        leaf = compile_leaf(fixed, gauge, class_q=trial)
        quality = copied_quality(leaf)
        from sat_qubo.shared_inverse_leaf import metrics
        leaf_metrics = metrics(leaf)
        rank = (leaf['variables'], leaf_metrics['maxQ'], leaf_metrics['nnz'], leaf_metrics['L1'])
        incumbent_rank = (None if best is None else
            (best['variables'], best['metrics']['maxQ'], best['metrics']['nnz'], best['metrics']['L1']))
        improved = best is None or (quality < tuple(best['COPY_quality']) if objective == 'COPY'
                                   else rank < incumbent_rank)
        if improved:
            from scripts.compile_sector_trace_mobius_leaf import verify_sector_witnesses
            from sat_qubo.shared_inverse_leaf import verify_shared_leaf, metrics
            leaf['symbolic_unit_audit'] = verify_sector_witnesses(fixed, leaf)
            leaf['verification'] = verify_shared_leaf(leaf, deadline=time.monotonic()+20)
            leaf['metrics'] = leaf_metrics; leaf['COPY_quality'] = quality
            leaf['coefficient_optimization_interface'] = objective
            leaf['class_state_truth_words'] = [sum(int(v) << j for j, v in enumerate(case['bits'][chosen, i])) for i in range(g)]
            leaf['construction'] = case['family']; best = leaf
            record['verified_quality'] = quality
        return True

    with gp.Model('multi_output_window_feasibility_first', env=env) as model:
        model.Params.Threads = 1; model.Params.SoftMemLimit = 1
        model.Params.Method = 1; model.Params.FeasibilityTol = 1e-9
        model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
        q = model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
        initial_rows = np.asarray(sorted(master_rows), dtype=np.int64)
        gap = model.addMConstr(case['F'][initial_rows], q, gp.GRB.GREATER_EQUAL, bounds[initial_rows].astype(float))
        eq = model.addMConstr(case['F'][chosen], q, gp.GRB.EQUAL, np.zeros(len(chosen)))
        model.setObjective(0); model.Params.TimeLimit = min(3. if g > 13 else 1., max(.01, deadline-time.monotonic()))
        model.optimize()
        records.append(dict(stage='unbounded_feasibility', numeric_status=int(model.Status), seconds=float(model.Runtime)))
        if model.Status == gp.GRB.INFEASIBLE:
            if seeded_separation:
                raise AssertionError('LP infeasibility contradicts the exact audited seed')
            proof = recover_farkas_conflict(matrix, bounds, matrix, chosen, gap.FarkasDual, eq.FarkasDual)
            if proof:
                verify_farkas_conflict(matrix, bounds, matrix, proof)
            return best, records, proof
        if not model.SolCount and not seeded_separation:
            return best, records, proof
        # Preserve the source graph only at its required witnesses. Other
        # arithmetic-valid zeros are allowed and can help the coefficient norm.
        radius = model.addVar(lb=2 if objective == 'COPY' else 0)
        gauges = list(map(int, chosen))
        gauges += [int(word) ^ (1 << j) for word in chosen for j in range(g)]
        gauges = list(dict.fromkeys(gauges))[:maximum_gauges]
        costs = None
        for gauge in gauges:
            if time.monotonic() >= deadline:
                break
            assert_counted_geometry(case['problem'], gauge)
            if costs is not None:
                model.remove(costs)
            T, shift = copied_norm_map(g, k, gauge)
            if objective == 'shared':
                # Same complete homogenized source coefficient rows, but no
                # COPY-home +1 or offset-port +1. No interface cost is hidden:
                # shared scores and the separate fully counted COPY score are
                # BOTH recorded on every exact positive.
                shift = np.zeros_like(shift)
            costs = model.addMConstr(np.vstack((T, -T)).astype(float), q, gp.GRB.LESS_EQUAL,
                np.concatenate((-shift, shift)).astype(float))
            # Above rows are T*q-radius<=-shift, -T*q-radius<=shift.
            model.update()
            for scalar in costs.tolist():
                model.chgCoeff(scalar, radius, -1.)
            model.setObjective(radius, gp.GRB.MINIMIZE)
            record = dict(stage='true_COPY_norm' if objective == 'COPY' else 'true_shared_norm',
                          gauge=gauge, numeric_status=int(model.Status))
            complete_relaxation = False; separation_rounds = 0
            while time.monotonic() < deadline:
                model.Params.TimeLimit = min(1., max(.01, deadline-time.monotonic()))
                model.optimize()
                record['numeric_status'] = int(model.Status)
                if not model.SolCount:
                    break
                values = case['F'] @ q.X-bounds
                violations = np.flatnonzero(values < -1e-7)
                if not len(violations):
                    complete_relaxation = True
                    break
                if not seeded_separation:
                    # Full-row LP: tolerate no numerically invalid positive.
                    record['numeric_cube_violation'] = float(values.min())
                    break
                novel = np.asarray([v for v in violations if int(v) not in master_rows], dtype=np.int64)
                if not len(novel):
                    record['numeric_cube_violation'] = float(values.min())
                    break
                if len(novel) > 2048:
                    novel = novel[np.argpartition(values[novel], 2047)[:2048]]
                model.addMConstr(case['F'][novel], q, gp.GRB.GREATER_EQUAL, bounds[novel].astype(float))
                master_rows.update(map(int, novel)); separation_rounds += 1
            record.update(separation_rounds=separation_rounds, master_gap_rows=len(master_rows),
                          full_cube_relaxation_verified=complete_relaxation)
            if complete_relaxation:
                record['numeric_radius'] = float(radius.X)
                relaxed = q.X.copy()
                for trial in common_denominator_candidates(q.X, matrix[chosen], maximum=4096, denominator_limit=64):
                    # Keep this gauge: do not spend the window budget scanning
                    # all2**g complements again after every positive LP.
                    if consider(trial, gauge, record):
                        break
                # Only the feasible relaxation can authorize this integer
                # coefficient polish. A fractional norm2 is not an integer
                # certificate, and a bounded timeout is never infeasibility.
                remaining = deadline-time.monotonic()
                if (record['numeric_radius'] <= 2+1e-7 and remaining > .05 and
                    (best is None or (best['COPY_quality'][1] if objective == 'COPY'
                                     else best['metrics']['maxQ']) > 2)):
                    q.VType = gp.GRB.INTEGER; q.Start = np.rint(relaxed)
                    radius.UB = 2; radius.Start = 2
                    model.Params.Method = -1; model.Params.MIPFocus = 1
                    integer_deadline = min(deadline, time.monotonic()+integer_seconds)
                    while time.monotonic() < integer_deadline:
                        model.Params.TimeLimit = max(.01, integer_deadline-time.monotonic())
                        model.optimize()
                        if not model.SolCount:
                            break
                        values = case['F'] @ q.X-bounds
                        violations = np.flatnonzero(values < -1e-7)
                        if not len(violations):
                            break
                        novel = np.asarray([v for v in violations if int(v) not in master_rows], dtype=np.int64)
                        if not seeded_separation or not len(novel):
                            break
                        if len(novel) > 2048:
                            novel = novel[np.argpartition(values[novel], 2047)[:2048]]
                        model.addMConstr(case['F'][novel], q, gp.GRB.GREATER_EQUAL, bounds[novel].astype(float))
                        master_rows.update(map(int, novel))
                    record['integer_norm2_status'] = int(model.Status)
                    record['integer_norm2_seconds'] = float(model.Runtime)
                    if model.SolCount:
                        rounded = np.rint(q.X).astype(np.int64)
                        if np.max(np.abs(q.X-rounded)) <= 1e-6:
                            consider(rounded, gauge, record)
                    q.VType = gp.GRB.CONTINUOUS; q.Start = gp.GRB.UNDEFINED
                    radius.UB = gp.GRB.INFINITY; radius.Start = gp.GRB.UNDEFINED
                    model.Params.Method = 1
                    record['master_gap_rows'] = len(master_rows)
            records.append(record)
            if best is not None and (best['COPY_quality'][1] if objective == 'COPY'
                                    else best['metrics']['maxQ']) <= 2:
                break
    return best, records, proof


def run(mode, output, seconds=80, maximum_gauges=64):
    import gurobipy as gp
    if mode not in ('parent512', 'replicate1024', 'replicate2048') or not 1 <= seconds <= 120 or not 1 <= maximum_gauges <= 416:
        raise ValueError('finite relation-window campaign required')
    started = time.monotonic(); deadline = started+seconds
    exponent = 11 if mode == 'replicate2048' else 10
    cases = ([(a, b) for a in product((0, 1), repeat=4) for b in product((0, 1), repeat=5)]
             if mode == 'parent512' else ([6, 15] if mode == 'replicate2048' else list(range(5, 11))))
    records = []; best = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for item in cases:
            if time.monotonic() >= deadline:
                break
            case = lifted512_case(*item) if mode == 'parent512' else replicated_product_case(item, exponent)
            # Preserve breadth: no one replicated coordinate may consume the
            # whole six-window campaign. Parent lifts mostly fail fast at LP.
            case_deadline = (min(deadline, time.monotonic()+seconds/len(cases))
                             if mode != 'parent512' else deadline)
            leaf, solves, proof = solve_window(case, env, case_deadline, maximum_gauges=maximum_gauges)
            row = dict(identity=item, solves=solves, exact_fixed_graph_Farkas_conflict=proof)
            if mode == 'parent512':
                row.update(radix=case['radix'], shifts=case['shifts'], top_state_ANF=case['top_state_ANF'])
            else:
                row.update(replicated_mask=case['replicated_mask'], weight_split=case['weight_split'])
            if leaf is not None and (best is None or tuple(leaf['COPY_quality']) < tuple(best['COPY_quality'])):
                best = leaf; row['improvement'] = leaf['COPY_quality']
                print(dict(event='verified_multi_output_window', mode=mode, quality=leaf['COPY_quality']), flush=True)
            records.append(row)
            if best is not None and best['COPY_quality'][1] <= 2:
                break
    result = dict(format='cryptoqubo.trace-multi-output-window.v1', mode=mode, modulus=1 << exponent,
                  tested=len(records), proposed=len(cases), records=records, best_certificate=best,
                  seconds=time.monotonic()-started, global_minimality_proved=False,
                  uniform_linear_recurrence_proved=False, public_catalog_mutated=False,
                  scope='Fixed small relation graphs and explicit nonzero radix coordinates. '
                        'LP feasibility first, then counted COPY coefficient polish. '
                        'Negative certificates exclude their fixed graph, not ANY representatives or all encodings.')
    atomic_json(output, result)
    print(dict(mode=mode, tested=len(records), best=best['COPY_quality'] if best else None), flush=True)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode', choices=('parent512', 'replicate1024', 'replicate2048'), required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=80)
    p.add_argument('--maximum-gauges', type=int, default=64)
    args = p.parse_args()
    run(args.mode, args.output, args.seconds, args.maximum_gauges)
