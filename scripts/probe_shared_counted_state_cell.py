"""LP-first exact counted-state replacement for finite shared inverse leaves.

Equal decoder vectors contribute through the population count of their bits.
Replace a group by binary count digits; retain the other coordinates. A digit
whose decoder vector wraps to zero is made explicit in BOTH decoders by an
opposite half-modulus shift. The energy-free half-unit bit transports this
shift bijectively, so unit coverage is not lost. All COPY costs are counted.

Numeric decoder transport is automatic. Quadratic separation is NOT: it is
tested against the full small cube, allowing additional semantically valid
zeros. If the prescribed counter witnesses fail, an optional ANY master may
choose different witnesses per unit coset. This is no linear-size theorem.
"""
from __future__ import annotations
import argparse
from itertools import combinations
from pathlib import Path
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features, rational_integer_candidate, common_denominator_candidates
from scripts.search_free_orbit_fiber_rechart import contracted_domain, copied_quality
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, verify_shared_leaf


def projection(source, group):
    con = contracted_domain(source); m = source['modulus']; axes = con['axes']
    if not group or len(set(group)) != len(group) or any(i not in axes for i in group):
        raise ValueError('distinct nonfree source coordinates required')
    pair = (source['left_weights'][group[0]], source['right_weights'][group[0]])
    if not any(pair) or any((source['left_weights'][i], source['right_weights'][i]) != pair for i in group):
        raise ValueError('nonzero identical decoder vectors required')
    kept = tuple(i for i in axes if i not in group); digit_width = len(group).bit_length()
    columns = [axes.index(i) for i in group]; count = con['prefix']['bits'][:, columns].sum(axis=1)
    bits = np.column_stack((con['prefix']['bits'][:, [axes.index(i) for i in kept]],
                            np.column_stack([(count >> j) & 1 for j in range(digit_width)])))
    left = [source['left_weights'][i] for i in kept]; right = [source['right_weights'][i] for i in kept]
    absorbed = []
    for j in range(digit_width):
        a = pair[0] * (1 << j) % m; b = pair[1] * (1 << j) % m
        if not a and not b:
            a = b = m//2; absorbed.append(len(left))
        left.append(a); right.append(b)
    n = bits.shape[1]; words = bits @ np.asarray([1 << i for i in range(n)], dtype=np.int64)
    if len(set(map(int, words))) != len(words):
        raise ValueError('counter projection merged distinct low unit labels')
    half = next((i for i in con['free'] if source['right_weights'][i] == m//2
                 and source['left_weights'][i] == m//2), None)
    if half is None:
        raise ValueError('independent free half-modulus bit required for absorption')
    x = (source['left_offset'] + bits @ np.asarray(left)) % m
    y = (source['right_offset'] + bits @ np.asarray(right)) % m
    if np.any(x*y % m != 1) or set(map(int, y % con['step'])) != set(range(1, con['step'], 2)):
        raise AssertionError('counter decoder transport failed')
    return dict(source=source, con=con, group=tuple(group), kept=kept, prefix_bits=bits,
                prefix_words=words, prefix_variables=n, left=tuple(left), right=tuple(right),
                absorbed_digit_columns=tuple(absorbed), half_transport_axis=half)


def instantiate(projected, prefix_q):
    source = projected['source']; m = source['modulus']; p = projected['prefix_variables']; free = projected['con']['free']; n = p+len(free)
    if len(prefix_q) != p+p*(p-1)//2+1:
        raise ValueError('constant-last quadratic prefix required')
    pair_q = dict(zip(combinations(range(p), 2), prefix_q[p:-1]))
    q = tuple(map(int, prefix_q[:p])) + (0,)*len(free) + tuple(int(pair_q.get(pair, 0)) for pair in combinations(range(n), 2)) + (int(prefix_q[-1]),)
    leaf = dict(modulus=m, target=1, variables=n, coefficients=q,
                left_offset=source['left_offset'], right_offset=source['right_offset'],
                left_weights=projected['left']+tuple(source['left_weights'][i] for i in free),
                right_weights=projected['right']+tuple(source['right_weights'][i] for i in free),
                auxiliary_bits=0, construction='counted_state_projection_with_explicit_high_unit_transport',
                replaced_source_coordinates=projected['group'], absorbed_counter_digit_columns=projected['absorbed_digit_columns'],
                interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
                uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    leaf['auxiliary_bits'] = sum(not a and not b for a, b in zip(leaf['left_weights'], leaf['right_weights']))
    if leaf['auxiliary_bits']:
        raise AssertionError('hidden auxiliary after digit transport')
    return leaf


def cube(projected):
    p = projected['prefix_variables']; source = projected['source']; m = source['modulus']
    if p > 15:
        raise ValueError('dense small-cell cube limited to15 variables')
    bits, F = features(np.arange(1 << p, dtype=np.uint64), p)
    x = (source['left_offset']+bits @ np.asarray(projected['left'], dtype=np.int64)) % m
    y = (source['right_offset']+bits @ np.asarray(projected['right'], dtype=np.int64)) % m
    if np.any(x % 2 != 1) or np.any(y % 2 != 1):
        raise ValueError('odd-unit high-translation argument required')
    semantic = x*y % m == 1; required = np.zeros(1 << p, dtype=bool); required[projected['prefix_words']] = True
    if not np.all(semantic[required]):
        raise AssertionError('required projected witnesses are invalid')
    return F.astype(float), semantic, required, y % projected['con']['step']


def search(projected, output, *, seconds=40, any_seconds=0):
    import gurobipy as gp
    if not 1 <= seconds <= 90 or not 0 <= any_seconds <= 60:
        raise ValueError('short bounded LP/ANY search required')
    started = time.monotonic(); F, semantic, required, labels = cube(projected)
    p = projected['prefix_variables']; source = projected['source']; report = dict(
        format='cryptoqubo.counted-shared-state-cell.v1', modulus=source['modulus'],
        old_physical_variables=source['variables'], new_physical_variables=p+3,
        replaced_coordinates=projected['group'], counter_digit_count=len(projected['group']).bit_length(),
        absorbed_digit_columns=projected['absorbed_digit_columns'], semantic_valid_prefixes=int(sum(semantic)),
        prescribed_zero_prefixes=int(sum(required)), baseline_COPY_quality=copied_quality(source),
        LP_first=True, public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    shared = np.asarray([int(bool(a and b)) for a, b in zip(projected['left'], projected['right'])])
    best = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for any_mode in (False, True):
            if any_mode and (best is not None or not any_seconds):
                break
            with gp.Model('counted_state_ANY_separator' if any_mode else 'counted_state_LP_separator', env=env) as model:
                model.Params.Threads = 1; model.Params.SoftMemLimit = 1
                model.Params.FeasibilityTol = 1e-9; model.Params.IntFeasTol = 1e-9
                model.Params.TimeLimit = any_seconds if any_mode else seconds
                q = model.addMVar(F.shape[1], lb=-4096 if any_mode else -gp.GRB.INFINITY,
                                  ub=4096 if any_mode else gp.GRB.INFINITY)
                model.addMConstr(F, q, gp.GRB.GREATER_EQUAL, np.zeros(len(F)))
                model.addMConstr(F[~semantic], q, gp.GRB.GREATER_EQUAL, np.ones(sum(~semantic)))
                if not any_mode:
                    model.addMConstr(F[required], q, gp.GRB.EQUAL, np.zeros(sum(required)))
                    bound = model.addVar(lb=2)
                    offsets = np.zeros(F.shape[1]); offsets[:p] = shared; offsets[-1] = 1
                    model.addConstr(q+offsets <= bound); model.addConstr(q+offsets >= -bound)
                    model.setObjective(bound, gp.GRB.MINIMIZE)
                else:
                    model.Params.MIPFocus = 1; model.Params.PreSOS1BigM = 0; model.Params.SolutionLimit = 1
                    legal = np.flatnonzero(semantic); select = model.addMVar(len(legal), vtype=gp.GRB.BINARY)
                    for label in range(1, projected['con']['step'], 2):
                        rows = np.flatnonzero(labels[legal] == label)
                        if not len(rows):
                            raise AssertionError('lost unit-coset coverage')
                        model.addConstr(select[rows].sum() >= 1)
                    for variable, row in zip(select.tolist(), legal):
                        model.addGenConstrIndicator(variable, True, gp.LinExpr(F[row].tolist(), q.tolist()), gp.GRB.EQUAL, 0)
                    model.setObjective(0)
                model.optimize(); mode = 'ANY' if any_mode else 'LP'
                report[mode+'_numeric_status'] = int(model.Status); report[mode+'_nodes'] = float(model.NodeCount)
                if model.SolCount:
                    values_float = q.X
                    report[mode+'_continuous_coefficients'] = values_float.tolist()
                    report[mode+'_numeric_objective'] = float(model.ObjVal)
                    zero_rows = np.abs(F @ values_float) < 1e-6
                    trials = common_denominator_candidates(values_float, F[zero_rows], maximum=4096, denominator_limit=256)
                    direct = rational_integer_candidate(values_float)
                    if direct is not None:
                        from itertools import chain
                        trials = chain((direct,), trials)
                    for trial in trials:
                        values = np.asarray(trial, dtype=np.int64); energies = F.astype(np.int64) @ values
                        zeros = np.flatnonzero(energies == 0)
                        if np.all(energies >= 0) and np.all(energies[~semantic] >= 1) and set(map(int, labels[zeros])) == set(range(1, projected['con']['step'], 2)):
                            candidate = instantiate(projected, tuple(map(int, trial)))
                            candidate['verification'] = verify_shared_leaf(candidate, deadline=time.monotonic()+25)
                            candidate['metrics'] = metrics(candidate); candidate['COPY_quality'] = copied_quality(candidate)
                            if best is None or candidate['COPY_quality'] < best['COPY_quality']:
                                best = candidate
                            if best['COPY_quality'][1] <= 2:
                                break
    report.update(verified=best is not None, best_certificate=best,
                  practical_verified=best is not None and best['COPY_quality'][1] <= 64,
                  seconds=time.monotonic()-started,
                  scope='Finite count-coordinate chart; LP negatives fix prescribed witnesses; ANY bound4096/timeouts are not global infeasibility')
    atomic_json(output, report)
    print({k: report[k] for k in ('modulus', 'old_physical_variables', 'new_physical_variables', 'verified', 'practical_verified', 'seconds')}, flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, required=True); parser.add_argument('--group', required=True)
    parser.add_argument('--seconds', type=float, default=30); parser.add_argument('--any-seconds', type=float, default=0)
    parser.add_argument('--output', type=Path, required=True); args = parser.parse_args()
    source = compile_shared_inverse_leaf(args.modulus)
    search(projection(source, tuple(map(int, args.group.split(',')))), args.output, seconds=args.seconds, any_seconds=args.any_seconds)
