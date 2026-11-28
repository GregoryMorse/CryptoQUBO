"""LP-first trace-coordinate synthesis with optional redundant output digits.

The trace correction is divisible by 64 after subtracting 16*v_0. Its
small residue can use *any* covering digit radix, not just binary. With
redundancy, choose one or more zero witnesses per input fibre (ANY), never
require every valid representation to be zero. No auxiliary state is hidden.
"""
from __future__ import annotations
import argparse
from itertools import combinations, product
from pathlib import Path
import random
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf, verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features, atomic_json, common_denominator_candidates
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, metrics


def digit_radices(width, extra=0):
    if not 1 <= width <= 5 or extra not in (0, 1):
        raise ValueError('finite width1..5 and at most one redundant digit')
    d = 1 << width
    if not extra:
        return tuple(product(*(range(1 << j, d, 1 << (j+1)) for j in range(width))))
    # Binary+one misses e.g. the known512 correction weights(7,6,4,4).
    # Keep every valuation-preserving minimum chart plus one digit, up to
    # free output-coordinate permutation.
    bases = digit_radices(width)
    return tuple(sorted({tuple(sorted((*base, weight))) for base in bases for weight in range(1, d)}))


def coordinate_case(exponent, radix, shifts):
    if not 7 <= exponent <= 11:
        raise ValueError('finite exponent7..11 required')
    parent = class_problem(exponent, folded_high=True)
    m, k, s = 1 << exponent, exponent-5, exponent-6
    d = 1 << s
    radix = tuple(map(int, radix)); shifts = tuple(map(int, shifts))
    if not s <= len(radix) <= s+1 or any(not 0 < w < d for w in radix):
        raise ValueError('nonzero correction radix of minimum width or one extra')
    if len(shifts) != k+1 or any(not 0 <= a < d for a in shifts):
        raise ValueError('one modular linear shift per input plus offset')
    raw, _ = features(np.arange(1 << k, dtype=np.uint64), k)
    f = np.asarray(parent['correction_values'], dtype=np.int64)
    if np.any((f-raw[:, 0]) % 4):
        raise AssertionError('trace correction is not divisible by64')
    residual = ((f-raw[:, 0])//4 + raw.astype(np.int64) @ np.asarray(shifts[:k]) + shifts[k]) % d
    out_bits, _ = features(np.arange(1 << len(radix), dtype=np.uint64), len(radix))
    out_values = out_bits.astype(np.int64) @ np.asarray(radix) % d
    if not set(map(int, residual)) <= set(map(int, out_values)):
        raise ValueError('correction digits omit a required input fibre')
    trace = tuple(int(a) % m for a in np.asarray([16]+[0]*(k-1))-64*np.asarray(shifts[:k])) + tuple(64*w for w in radix)
    right = tuple(4*(1 << j) for j in range(k)) + (0,)*len(radix)
    offset = (2-64*shifts[k]) % m
    g = k+len(radix)
    bits, F = features(np.arange(1 << g, dtype=np.uint64), g)
    labels = bits[:, :k].astype(np.int64) @ np.asarray([1 << i for i in range(k)])
    u = (1+bits.astype(np.int64) @ np.asarray(right)) % m
    t = (offset+bits.astype(np.int64) @ np.asarray(trace)) % m
    valid = (t-u)*u % m == 1
    groups = [np.flatnonzero(valid & (labels == label)) for label in range(1 << k)]
    if any(not len(group) for group in groups):
        raise AssertionError('numeric trace coordinates lost an input fibre')
    problem = dict(parent, masks=tuple(range(g)), right_weights=right, trace_weights=trace, trace_offset=offset)
    result = dict(problem=problem, bits=bits, F=F.astype(float), integerF=F.astype(np.int64),
                  valid=valid, groups=groups, radix=radix, shifts=shifts)
    if exponent == 9 and radix == (7, 6, 4, 4) and shifts == (5, 7, 4, 0, 0):
        from sat_qubo.sector_trace_inverse import RELATION_CELL
        result['known_cell_q'] = RELATION_CELL
        result['known_cell_words'] = [sum(int(v & mask == mask) << i for i, mask in enumerate(parent['masks'])) for v in range(16)]
    return result


def verify_trial(case, q, deadline):
    energy = case['integerF'] @ np.asarray(q, dtype=np.int64)
    if np.any(energy < 0) or np.any(energy[~case['valid']] < 1):
        return None
    selected = []
    for group in case['groups']:
        zeros = group[energy[group] == 0]
        if not len(zeros):
            return None
        selected.append(int(zeros[0]))
    problem = dict(case['problem'], zero_rows=case['bits'][selected].tolist(), coefficients=q)
    g = len(problem['masks']); best = None
    # A bounded coordinate-gauge search; always include the ungauged point.
    for gauge in range(1 << g):
        if best is not None and time.monotonic() >= deadline:
            break
        leaf = compile_leaf(problem, gauge, class_q=q); score = copied_quality(leaf)
        if best is None or score < tuple(best['COPY_quality']):
            best = dict(leaf, COPY_quality=score)
    best['symbolic_unit_audit'] = verify_sector_witnesses(problem, best)
    best['verification'] = verify_shared_leaf(best, deadline=time.monotonic()+25)
    best['metrics'] = metrics(best)
    best.update(construction='arbitrary_trace_digit_radix_ANY_common_XOR',
                correction_radix=case['radix'], correction_shifts=case['shifts'],
                class_product_masks=[],
                class_state_truth_words=[sum(int(b) << j for j, b in enumerate(case['bits'][selected, i])) for i in range(g)])
    return best


def solve_case(case, env, deadline, any_seconds=0):
    import gurobipy as gp
    F = case['F']; records = []; best = None
    unique = all(len(group) == 1 for group in case['groups'])
    # Unique fibres have no alternative transversal: don't re-solve the
    # same LP or launch a pointless selector MILP on them.
    for strategy in ('min_weight',) if unique else ('min_weight', 'max_weight', 'ANY'):
        if time.monotonic() >= deadline or (strategy == 'ANY' and not any_seconds):
            break
        with gp.Model('trace_radix_'+strategy, env=env) as model:
            model.Params.Threads = 1; model.Params.SoftMemLimit = 1
            model.Params.FeasibilityTol = 1e-9; model.Params.IntFeasTol = 1e-9
            model.Params.TimeLimit = min(0.7 if strategy != 'ANY' else any_seconds, max(0.05, deadline-time.monotonic()))
            q = model.addMVar(F.shape[1], lb=-4096 if strategy == 'ANY' else -gp.GRB.INFINITY,
                              ub=4096 if strategy == 'ANY' else gp.GRB.INFINITY)
            model.addMConstr(F, q, gp.GRB.GREATER_EQUAL, (~case['valid']).astype(float))
            selected = []
            if strategy != 'ANY':
                for group in case['groups']:
                    selected.append(int(min(group, key=lambda w: (
                        (1 if strategy == 'min_weight' else -1)*int(w).bit_count(), int(w)))))
                model.addMConstr(F[selected], q, gp.GRB.EQUAL, np.zeros(len(selected)))
                B = model.addVar(lb=0); model.addConstr(q <= B); model.addConstr(q >= -B)
                model.setObjective(B, gp.GRB.MINIMIZE)
            else:
                # Witness selectors are search variables, NOT QUBO auxiliaries.
                model.Params.MIPFocus = 1; model.Params.PreSOS1BigM = 0
                model.Params.SolutionLimit = 1
                legal = np.flatnonzero(case['valid'])
                select = model.addMVar(len(legal), vtype=gp.GRB.BINARY)
                positions = {int(row): j for j, row in enumerate(legal)}
                for group in case['groups']:
                    model.addConstr(select[[positions[int(w)] for w in group]].sum() >= 1)
                for variable, row in zip(select.tolist(), legal):
                    model.addGenConstrIndicator(variable, True, gp.LinExpr(F[row].tolist(), q.tolist()), gp.GRB.EQUAL, 0)
                if 'known_cell_q' in case:
                    q.Start = np.asarray(case['known_cell_q'], dtype=float)
                    known = set(case['known_cell_words'])
                    select.Start = np.asarray([int(row in known) for row in legal])
                model.setObjective(0)
            model.optimize()
            record = dict(strategy=strategy, numeric_status=int(model.Status), seconds=float(model.Runtime))
            if model.SolCount:
                record['numeric_objective'] = float(model.ObjVal)
                zeros = np.abs(F @ q.X) < 1e-6
                for trial in common_denominator_candidates(q.X, case['integerF'][zeros], maximum=4096, denominator_limit=256):
                    leaf = verify_trial(case, trial, deadline)
                    if leaf is not None:
                        best = leaf; record['verified_COPY_quality'] = leaf['COPY_quality']; break
            records.append(record)
            if best is not None:
                break
    return best, records


def search(exponent, output, *, extra=0, samples=1024, seconds=50, any_seconds=0, seed=362):
    import gurobipy as gp
    if not 1 <= seconds <= 90 or not 0 <= any_seconds <= 5 or not 1 <= samples <= 4096:
        raise ValueError('finite short coordinate search required')
    started = time.monotonic(); deadline = started+seconds
    k, s = exponent-5, exponent-6; d = 1 << s
    parent = class_problem(exponent, folded_high=True)
    theta = [(int(v)-(word & 1))//4 % d for word, v in enumerate(parent['correction_values'])]
    single = tuple((-theta[1 << j]) % d for j in range(k))
    shifts = [(0,)*k+(0,), single+(0,)]
    rng = random.Random(seed+exponent)
    radices = digit_radices(s, extra)
    proposals = []
    # Prioritize deleting state weights from the successful monomial parent,
    # rather than trying arbitrary digit alphabets first.
    parent_radix = tuple(w//64 for mask, w in zip(parent['masks'], parent['trace_weights']) if mask.bit_count() >= 2)
    wanted = s+extra
    if len(parent_radix) >= wanted:
        for indices in combinations(range(len(parent_radix)), wanted):
            radix = tuple(parent_radix[i] for i in indices)
            if all(0 < w < d for w in radix):
                proposals.append((radix, single+(0,)))
    proposals += [(radix, a) for radix in radices for a in shifts]
    proposals += [(rng.choice(radices), tuple(rng.randrange(d) for _ in range(k+1))) for _ in range(samples)]
    proposals = list(dict.fromkeys(proposals)); records = []; best = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for radix, a in proposals:
            if time.monotonic() >= deadline:
                break
            try:
                case = coordinate_case(exponent, radix, a)
            except ValueError as error:
                records.append(dict(radix=radix, shifts=a, rejected_numeric_coverage=str(error)))
                continue
            leaf, statuses = solve_case(case, env, deadline, any_seconds)
            record = dict(radix=radix, shifts=a, solves=statuses)
            if leaf is not None and (best is None or tuple(leaf['COPY_quality']) < tuple(best['COPY_quality'])):
                best = leaf; record['improvement'] = leaf['COPY_quality']
                print(dict(event='verified_trace_radix', exponent=exponent, quality=leaf['COPY_quality']), flush=True)
            records.append(record)
            if best is not None and exponent >= 9:
                break
    report = dict(format='cryptoqubo.trace-radix-coordinate-search.v1', modulus=1 << exponent,
                  correction_radix_extra=extra, proposals=len(proposals), tested=len(records),
                  complete_over_proposals=len(records) == len(proposals), records=records,
                  best_certificate=best, verified=best is not None, seconds=time.monotonic()-started,
                  uniform_linear_recurrence_proved=False, public_catalog_mutated=False,
                  scope='Finite chosen correction radices and affine shifts only. LP before bounded ANY; timeouts are not infeasibility. Exact full shared cube before a result.')
    atomic_json(output, report)
    print(dict(modulus=1 << exponent, tested=len(records), verified=best is not None, seconds=report['seconds']), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exponent', type=int, required=True); parser.add_argument('--extra', type=int, default=0)
    parser.add_argument('--samples', type=int, default=1024); parser.add_argument('--seconds', type=float, default=50)
    parser.add_argument('--any-seconds', type=float, default=0); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    search(args.exponent, args.output, extra=args.extra, samples=args.samples, seconds=args.seconds, any_seconds=args.any_seconds)
