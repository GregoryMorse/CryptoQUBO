"""LP-first separation directly in bounded physical coefficient coordinates.

No kernel-coordinate box or pre-expanded 1.7-million-row model is used.
Every accepted integer point still needs a separate exact global proof and
physical decoder/COPY composition before it can become a catalog entry.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time

import numpy as np
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.synthesize_native_zero_basis import nearby_words, near_energies, hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.repair_native_energy_metric import global_counterexample


def choose_rows(words, energies, invalid, active, maximum=1024):
    """Diversified floating/integer violations; never truncate float energies."""
    W, E, I = map(np.asarray, (words, energies, invalid))
    if W.shape != E.shape or W.shape != I.shape or W.ndim != 2 or type(maximum) is not int or not 1 <= maximum <= 4096:
        raise ValueError('matching flip-window arrays required')
    candidates = []
    for j in range(len(W)):
        bad = np.flatnonzero(I[j] & (E[j] < 1 - 1e-6))
        if len(bad):
            for index in bad[np.argsort(E[j, bad], kind='stable')[:2]]:
                w = int(W[j, index])
                if w not in active:
                    candidates.append((float(E[j, index]), j, w))
    candidates.sort()
    result, seen = [], set()
    for _, _, word in candidates:
        if word not in seen:
            seen.add(word)
            result.append(word)
            if len(result) >= maximum:
                break
    return result


def solve(zeros, independent_rows, n, known, output, *, cap=64, seconds=180,
          seed=None, parent=None, metadata=None, threads=2, backend='gurobi', continuous_only=False):
    if continuous_only and backend!='highspy':
        raise ValueError('continuous-only continuation currently requires the stateful native backend')
    if backend == 'highs':
        return solve_highs(zeros, independent_rows, n, known, output, cap=cap,
                           seconds=seconds, seed=seed, metadata=metadata, threads=threads)
    if backend == 'highspy':
        from scripts.solve_highspy_coefficient_separation import solve as native_highs
        return native_highs(zeros, independent_rows, n, known, output, cap=cap,
                           seconds=seconds, seed=seed, metadata=metadata, threads=threads, continuous_only=continuous_only)
    if backend != 'gurobi':
        raise ValueError('explicit supported solver backend required')
    import gurobipy as gp
    began = time.monotonic()
    deadline = began + seconds
    zeros, known = list(map(int, zeros)), set(map(int, known))
    d = n * (n + 1) // 2 + 1
    if (not 1 <= n <= 40 or len(zeros) > 2048 or not 1 <= cap <= 128
            or not 1 <= threads <= 2 or not 3 <= seconds <= 300):
        raise ValueError('reviewed finite native coefficient model required')
    if known & set(zeros) or any(not 0 <= w < 1 << n for w in known):
        raise ValueError('invalid positive-word constraint')
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    indices = np.asarray(independent_rows, dtype=np.int64)
    if indices.ndim != 1 or len(set(map(int, indices))) != len(indices) or np.any(indices < 0) or np.any(indices >= len(Z)):
        raise ValueError('literal selected zero-row indices required')
    seed = np.zeros(d) if seed is None else np.asarray(seed, dtype=float)
    if seed.shape != (d,) or not np.all(np.isfinite(seed)) or np.max(np.abs(Z @ seed), initial=0) > 1e-5:
        raise ValueError('seed must preserve every required zero')
    W, invalid = nearby_words(zeros, n)
    result = dict(format='cryptoqubo.direct-native-coefficient-separation.v1',
                  status='building_direct_native_model', physical_native_bits=n,
                  integer_native_coefficients=d, independent_zero_rows=indices.tolist(),
                  complete_good_zero_words=zeros, inherited_invalid_words=sorted(known),
                  invalid_words=sorted(known), cap=cap, trace=[], candidates=[],
                  no_restricted_integer_kernel_coordinate_box=True,
                  global_positivity_NOT_proved=True, public_catalog_mutated=False,
                  uniform_linear_compiler_proved=False)
    if metadata:
        result.update(metadata)
    def save():
        result.update(seconds=time.monotonic()-began, invalid_words=sorted(known))
        atomic_json(output, result)
    save()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', threads)
        env.start()
        with gp.Model('direct_native_original_zero_rows', env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = threads
            model.Params.SoftMemLimit = 3
            model.Params.Method = 1
            model.Params.Aggregate = 0
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            q = model.addMVar(d, lb=-cap, ub=cap)
            model.addMConstr(sparse.csr_matrix(Z[indices]), q, gp.GRB.EQUAL, np.zeros(len(indices)))
            distance = model.addMVar(d, lb=0)
            model.addConstr(distance >= q-seed)
            model.addConstr(distance >= seed-q)
            model.setObjective(distance.sum())
            active = set()
            def add(words):
                fresh = sorted(set(map(int, words))-active)
                if not fresh:
                    return
                if set(fresh) & set(zeros):
                    raise ValueError('good word cannot be a positivity cut')
                _, F = features(fresh, n)
                model.addMConstr(sparse.csr_matrix(F), q, gp.GRB.GREATER_EQUAL, np.ones(len(fresh)))
                active.update(fresh)
                known.update(fresh)
            add(known)
            model.update()
            _, start_rows = features(sorted(active), n)
            if (np.max(np.abs(seed), initial=0) <= cap
                    and np.all(start_rows.astype(np.int64)@seed >= 1-1e-7)):
                # A verified refined LP point is a feasible primal start,
                # not merely a target for another cold phase-I solve.
                q.PStart = seed
                distance.PStart = np.zeros(d)
                model.Params.LPWarmStart = 2
                result['feasible_LP_primal_start_supplied'] = True
            integer_mode = False
            for iteration in range(128):
                remaining = deadline-time.monotonic()
                if remaining < 3:
                    break
                model.Params.TimeLimit = min(45 if integer_mode else 25, remaining-2)
                model.optimize()
                row = dict(iteration=iteration, integer_mode=integer_mode,
                           solver_status=int(model.Status), sol_count=int(model.SolCount),
                           active_rows=len(active), iterations=float(model.IterCount),
                           runtime=float(model.Runtime))
                result['trace'].append(row)
                if not model.SolCount:
                    save()
                    if model.Status == gp.GRB.INFEASIBLE:
                        result['status'] = 'solver_fixed_native_cap_infeasible_NO_external_certificate'
                        break
                    continue
                point = np.asarray(q.X)
                if integer_mode:
                    point = np.rint(point).astype(np.int64)
                words = sorted(active)
                _, F = features(words, n)
                energies = F.astype(np.int64) @ point
                tolerance = 0 if integer_mode else 1e-6
                if (np.max(np.abs(Z @ point), initial=0) > tolerance
                        or np.max(np.abs(point), initial=0) > cap+tolerance
                        or np.any(energies < 1-tolerance)):
                    raise ValueError('point failed complete original-zero/retained-word replay')
                near = near_energies(point, n, zeros)
                bad = invalid & (near < 1-tolerance)
                row.update(maxQ=float(np.max(np.abs(point))), radius_two_violations=int(np.sum(bad)))
                result['last_numeric_coefficients'] = point.tolist()
                if np.any(bad):
                    cuts = choose_rows(W, near, invalid, active)
                    if not cuts:
                        raise ValueError('violated neighborhood could not supply a new exact word')
                    add(cuts)
                    row['new_radius_two_cuts'] = len(cuts)
                    save()
                    continue
                row['all_radius_two_words_checked'] = True
                if not integer_mode:
                    result.update(status='continuous_all_radius_two_feasible_NOT_integer_or_global',
                                  numeric_coefficients=point.tolist())
                    save()
                    q.VType = gp.GRB.INTEGER
                    scale = max(1., min(4., .8*cap/max(1., float(np.max(np.abs(point))))))
                    q.Start = np.clip(np.rint(scale*point), -cap, cap)
                    result['integer_start_margin_scale'] = scale
                    model.Params.MIPFocus = 1
                    model.Params.Heuristics = .5
                    model.Params.SolutionLimit = 1
                    model.setObjective(0)
                    integer_mode = True
                    continue
                candidate = tuple(map(int, point))
                record = dict(coefficients=list(candidate), maxQ=max(map(abs, candidate)),
                              all_original_zeros_exactly_checked=True,
                              all_retained_words_exactly_checked=True,
                              all_radius_two_words_exactly_checked=True)
                result['candidates'].append(record)
                word, complete, checks = hamming_counterexample(candidate, n, zeros, 3, min(5, max(.01, deadline-time.monotonic()-1)))
                record.update(radius_three_complete=complete, radius_three_checks=checks)
                if word is not None:
                    record['radius_three_counterexample'] = dict(word=word, energy=evaluate(candidate, word, n))
                    add([word])
                    save()
                    continue
                if parent is not None and deadline-time.monotonic() > 1:
                    counter = global_counterexample(env, parent, candidate, n, min(4, deadline-time.monotonic()))
                    record['global_MILP_query'] = counter
                    if counter.get('word') is not None:
                        add([counter['word']])
                        save()
                        continue
                result.update(status='integer_native_neighborhood_point_REQUIRES_exact_global_proof',
                              coefficients=list(candidate), maxQ=max(map(abs, candidate)))
                save()
                return result
            if result['status'] != 'solver_fixed_native_cap_infeasible_NO_external_certificate':
                result['status'] = 'direct_native_separation_unresolved_NOT_infeasibility'
            save()
    return result


def solve_highs(zeros, independent_rows, n, known, output, *, cap=64, seconds=180,
                seed=None, metadata=None, threads=2):
    """License-free same native LP/MILP; no floating result is a proof."""
    import warnings
    from scipy.optimize import linprog, milp, Bounds, LinearConstraint, OptimizeWarning
    began = time.monotonic()
    deadline = began + seconds
    zeros, known = list(map(int, zeros)), set(map(int, known))
    d = n*(n+1)//2+1
    if not 1 <= n <= 40 or not 1 <= len(zeros) <= 2048 or not 1 <= cap <= 128 or not 1 <= threads <= 2 or not 3 <= seconds <= 300:
        raise ValueError('reviewed bounded native HiGHS model required')
    if known & set(zeros) or any(not 0 <= w < 1 << n for w in (*zeros, *known)):
        raise ValueError('literal disjoint good and invalid words required')
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    indices = np.asarray(independent_rows, dtype=np.int64)
    if indices.ndim != 1 or len(set(map(int, indices))) != len(indices) or np.any(indices < 0) or np.any(indices >= len(Z)):
        raise ValueError('selected literal zero rows required')
    seed = np.zeros(d) if seed is None else np.asarray(seed, dtype=float)
    if seed.shape != (d,) or not np.all(np.isfinite(seed)) or np.max(np.abs(Z@seed), initial=0) > 1e-5:
        raise ValueError('all-zero-preserving finite seed required')
    W, invalid = nearby_words(zeros, n)
    result = dict(format='cryptoqubo.direct-native-coefficient-separation.v1',
                  status='building_direct_native_model', backend='scipy-HiGHS',
                  physical_native_bits=n, integer_native_coefficients=d,
                  independent_zero_rows=indices.tolist(), complete_good_zero_words=zeros,
                  inherited_invalid_words=sorted(known), invalid_words=sorted(known),
                  cap=cap, trace=[], candidates=[], no_restricted_integer_kernel_coordinate_box=True,
                  global_positivity_NOT_proved=True, public_catalog_mutated=False,
                  uniform_linear_compiler_proved=False)
    if metadata:
        result.update(metadata)
    def save():
        result.update(seconds=time.monotonic()-began, invalid_words=sorted(known))
        atomic_json(output, result)
    save()
    Fzero = sparse.csc_matrix(Z[indices], dtype=float)
    eye = sparse.eye(d, format='csc')
    integer_mode = False
    for iteration in range(128):
        remaining = deadline-time.monotonic()
        if remaining < 3:
            break
        words = sorted(known)
        _, dense = features(words, n)
        F = sparse.csc_matrix(dense, dtype=float)
        time_slice = min(45 if integer_mode else 25, max(.1, remaining-2))
        started = time.monotonic()
        # SciPy explicitly forwards unrecognized options to its HiGHS wrapper.
        # threads is bounded here as well as by cgroup/affinity/OMP outside.
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='Unrecognized options detected.*', category=OptimizeWarning)
            warnings.filterwarnings('ignore', message='Unrecognized options detected.*', category=RuntimeWarning)
            if integer_mode:
                matrix = sparse.vstack((Fzero, F), format='csc')
                lo = np.r_[np.zeros(Fzero.shape[0]), np.ones(F.shape[0])]
                hi = np.r_[np.zeros(Fzero.shape[0]), np.full(F.shape[0], np.inf)]
                answer = milp(np.zeros(d), integrality=np.ones(d), bounds=Bounds(-cap, cap),
                              constraints=LinearConstraint(matrix, lo, hi),
                              options=dict(time_limit=time_slice, presolve=True, threads=threads))
            else:
                matrix = sparse.vstack((sparse.hstack((-F, sparse.csc_matrix((len(words), d)))),
                                        sparse.hstack((eye, -eye)), sparse.hstack((-eye, -eye))), format='csc')
                eq = sparse.hstack((Fzero, sparse.csc_matrix((Fzero.shape[0], d))), format='csc')
                answer = linprog(np.r_[np.zeros(d), np.ones(d)], A_ub=matrix,
                                 b_ub=np.r_[-np.ones(len(words)), seed, -seed],
                                 A_eq=eq, b_eq=np.zeros(Fzero.shape[0]),
                                 bounds=[(-cap, cap)]*d+[(0, None)]*d, method='highs-ds',
                                 options=dict(time_limit=time_slice, threads=threads,
                                              primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9))
        row = dict(iteration=iteration, integer_mode=integer_mode, solver_status=int(answer.status),
                   solver_message=str(answer.message), active_rows=len(words), runtime=time.monotonic()-started)
        result['trace'].append(row)
        if answer.x is None:
            save()
            if answer.status == 2:
                result['status'] = 'solver_fixed_native_cap_infeasible_NO_external_certificate'
            # scipy.optimize calls are stateless: retrying the identical
            # time-limited model would throw away the basis and repeat work.
            break
        point = np.asarray(answer.x[:d])
        if integer_mode:
            point = np.rint(point).astype(np.int64)
        tolerance = 0 if integer_mode else 1e-6
        if (np.max(np.abs(Z@point), initial=0) > tolerance or np.max(np.abs(point), initial=0) > cap+tolerance
                or np.any(dense.astype(np.int64)@point < 1-tolerance)):
            raise ValueError('HiGHS point failed complete zero/retained-word exact replay')
        near = near_energies(point, n, zeros)
        bad = invalid & (near < 1-tolerance)
        row.update(maxQ=float(np.max(np.abs(point))), radius_two_violations=int(np.sum(bad)))
        result['last_numeric_coefficients'] = point.tolist()
        if np.any(bad):
            fresh = choose_rows(W, near, invalid, known)
            if not fresh:
                raise ValueError('no new witness despite violated neighborhood')
            known.update(fresh)
            row['new_radius_two_cuts'] = len(fresh)
            save()
            continue
        row['all_radius_two_words_checked'] = True
        if not integer_mode:
            result.update(status='continuous_all_radius_two_feasible_NOT_integer_or_global', numeric_coefficients=point.tolist())
            save()
            integer_mode = True
            continue
        candidate = tuple(map(int, point))
        record = dict(coefficients=list(candidate), maxQ=max(map(abs, candidate)),
                      all_original_zeros_exactly_checked=True, all_retained_words_exactly_checked=True,
                      all_radius_two_words_exactly_checked=True)
        result['candidates'].append(record)
        word, complete, checks = hamming_counterexample(candidate, n, zeros, 3, min(5, max(.01, deadline-time.monotonic()-1)))
        record.update(radius_three_complete=complete, radius_three_checks=checks)
        if word is not None:
            record['radius_three_counterexample'] = dict(word=word, energy=evaluate(candidate, word, n))
            known.add(word)
            save()
            continue
        result.update(status='integer_native_neighborhood_point_REQUIRES_exact_global_proof',
                      coefficients=list(candidate), maxQ=max(map(abs, candidate)))
        save()
        return result
    if result['status'] != 'solver_fixed_native_cap_infeasible_NO_external_certificate':
        result['status'] = 'direct_native_separation_unresolved_NOT_infeasibility'
    save()
    return result


def run(kernel, cuts, seed_path, parent_path, output, cap=64, seconds=180, backend='gurobi', continuous_only=False):
    if output.exists():
        raise ValueError('fresh output required')
    raw = kernel.read_bytes()
    k = json.loads(raw)
    sha = hashlib.sha256(raw).hexdigest()
    if k['core_variables'] != 40 or not k['basis_proof']['full_rational_quadratic_zero_space_proved']:
        raise ValueError('reviewed complete native40 zero graph required')
    retained, sources = set(k['initial_invalid_words']), []
    for path in cuts:
        r = json.loads(path.read_text())
        if r['kernel_sha256'] != sha or r['source_query'] != k['source_query']:
            raise ValueError('retained words belong to another chart')
        retained.update(r['invalid_words'])
        sources.append(dict(path=path.as_posix(), sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    s = json.loads(seed_path.read_text())
    if s['kernel_sha256'] != sha or s['source_query'] != k['source_query']:
        raise ValueError('seed belongs to another chart')
    seed = s.get('refreshed_numeric_coefficients', s.get('last_numeric_coefficients'))
    if seed is None:
        raise ValueError('saved numerical seed required')
    parent = json.loads(parent_path.read_text())['parent_coefficients']
    if len(parent) != 821 or any(type(v) is not int for v in parent) or any(evaluate(tuple(parent), w, 40) for w in (*k['complete_good_zero_words'], *k['complete_conditional_wrong_words'])):
        raise ValueError('parent does not vanish on original conditional graph')
    binding = dict(kernel_sha256=sha, source_query=k['source_query'],
                   seed_sha256=hashlib.sha256(seed_path.read_bytes()).hexdigest(),
                   parent_sha256=hashlib.sha256(parent_path.read_bytes()).hexdigest(),
                   retained_cut_sources=sources,
                   solver_entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    if backend == 'highspy':
        binding['native_backend_source_sha256'] = hashlib.sha256((ROOT/'scripts/solve_highspy_coefficient_separation.py').read_bytes()).hexdigest()
    r = solve(k['complete_good_zero_words'], k['basis_proof']['independent_zero_rows'], 40,
              retained, output, cap=cap, seconds=seconds, seed=seed, parent=parent, metadata=binding, backend=backend, continuous_only=continuous_only)
    print(r['status'], r.get('maxQ'), len(r['trace']), r['seconds'], flush=True)


def control(output, backend='gurobi'):
    zeros, bad = [0, 1, 2, 7], [3, 4, 5, 6]
    positive = solve(zeros, list(range(4)), 3, bad, output.with_suffix('.positive.json'), cap=3, seconds=12, threads=1, backend=backend)
    negative = solve(zeros, list(range(4)), 3, bad, output.with_suffix('.negative.json'), cap=2, seconds=12, threads=1, backend=backend)
    if not positive.get('coefficients') or negative['status'] != 'solver_fixed_native_cap_infeasible_NO_external_certificate':
        raise ValueError('direct coefficient feasibility controls failed')
    _, F = features(range(8), 3)
    E = F.astype(np.int64) @ np.asarray(positive['coefficients'], dtype=np.int64)
    if set(map(int, np.flatnonzero(E == 0))) != set(zeros) or np.any(E[bad] < 1):
        raise ValueError('control failed direct full-cube exact audit')
    separation = solve(zeros, list(range(4)), 3, [bad[0]], output.with_suffix('.separation.json'),
                       cap=3, seconds=12, threads=1, backend=backend)
    if not separation.get('coefficients') or not any(row.get('new_radius_two_cuts') for row in separation['trace']):
        raise ValueError('incremental separation control did not discover the missing constraints')
    E = F.astype(np.int64) @ np.asarray(separation['coefficients'], dtype=np.int64)
    if set(map(int, np.flatnonzero(E == 0))) != set(zeros) or np.any(E[bad] < 1):
        raise ValueError('incremental control failed independent full-cube audit')
    atomic_json(output, dict(status='direct_native_coefficient_controls_passed', positive=positive,
                            negative=negative, incremental_separation=separation))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('kernel', 'seed', 'parent', 'output'):
        p.add_argument('--'+name, type=Path, required=name == 'output')
    p.add_argument('--cuts', type=Path, nargs='+')
    p.add_argument('--cap', type=int, default=64)
    p.add_argument('--seconds', type=float, default=180)
    p.add_argument('--control', action='store_true')
    p.add_argument('--backend', choices=('gurobi', 'highs', 'highspy'), default='gurobi')
    p.add_argument('--continuous-only',action='store_true')
    a = p.parse_args()
    if a.control:
        control(a.output, a.backend)
    else:
        run(a.kernel, a.cuts, a.seed, a.parent, a.output, a.cap, a.seconds, a.backend, a.continuous_only)
