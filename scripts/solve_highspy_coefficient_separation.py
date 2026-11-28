"""State-preserving native-coefficient HiGHS search; not a global proof.

Uses one norm helper instead of821 distance helpers. Original native
coefficient integrality is unrestricted inside the stated cap. First LP
uses IPM; subsequent LP cuts retain the simplex basis via the native API.
"""
import time
import numpy as np
from scipy import sparse
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.synthesize_native_zero_basis import nearby_words, near_energies, hamming_counterexample
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.solve_native_coefficient_separation import choose_rows


def solve(zeros, independent_rows, n, known, output, *, cap=64, seconds=180,
          seed=None, metadata=None, threads=2, continuous_only=False):
    import highspy as hs
    began = time.monotonic()
    deadline = began+seconds
    zeros, known = list(map(int, zeros)), set(map(int, known))
    d = n*(n+1)//2+1
    if not 1 <= n <= 40 or not 1 <= len(zeros) <= 2048 or not 1 <= cap <= 128 or not 1 <= threads <= 2 or not 3 <= seconds <= 300:
        raise ValueError('bounded reviewed native HiGHS problem required')
    if known & set(zeros) or any(not 0 <= w < 1 << n for w in (*zeros, *known)):
        raise ValueError('literal disjoint good and invalid words required')
    _, Z = features(zeros, n)
    Z = Z.astype(np.int64)
    indices = np.asarray(independent_rows, dtype=np.int64)
    if indices.ndim != 1 or len(set(map(int, indices))) != len(indices) or np.any(indices < 0) or np.any(indices >= len(Z)):
        raise ValueError('literal zero-row indices required')
    seed = np.zeros(d) if seed is None else np.asarray(seed, dtype=float)
    if seed.shape != (d,) or not np.all(np.isfinite(seed)) or np.max(np.abs(Z@seed), initial=0) > 1e-5:
        raise ValueError('seed does not preserve all good zeros')
    W, invalid = nearby_words(zeros, n)
    result = dict(format='cryptoqubo.direct-native-coefficient-separation.v1', backend='native-highspy',
                  solver_version=hs.Highs().version(), status='building_native_highs_model', physical_native_bits=n,
                  integer_native_coefficients=d, offline_total_variables=d+1,
                  complete_good_zero_words=zeros, independent_zero_rows=indices.tolist(),
                  inherited_invalid_words=sorted(known), cap=cap, trace=[], candidates=[],
                  no_restricted_integer_kernel_coordinate_box=True, native_model_and_LP_basis_preserved=True,
                  global_positivity_NOT_proved=True, public_catalog_mutated=False, uniform_linear_compiler_proved=False)
    if metadata:
        result.update(metadata)
    def save():
        result.update(seconds=time.monotonic()-began, invalid_words=sorted(known))
        atomic_json(output, result)
    save()
    h = hs.Highs()
    def check(status):
        if status != hs.HighsStatus.kOk:
            raise ValueError('native HiGHS API rejected model operation: '+str(status))
    for key, value in [('output_flag', False), ('threads', threads), ('primal_feasibility_tolerance', 1e-9),
                       ('dual_feasibility_tolerance', 1e-9), ('mip_feasibility_tolerance', 1e-9), ('solver', 'ipm')]:
        check(h.setOptionValue(key, value))
    check(h.addVars(d+1, np.r_[np.full(d, -cap), 0.], np.full(d+1, float(cap))))
    check(h.changeColCost(d, 1.))
    def rows(A, lo, hi):
        A = sparse.csr_matrix(A, dtype=float)
        check(h.addRows(A.shape[0], np.asarray(lo, dtype=float), np.asarray(hi, dtype=float),
                        A.nnz, A.indptr.astype(np.int32), A.indices.astype(np.int32), A.data))
    rows(sparse.hstack((sparse.csr_matrix(Z[indices]), sparse.csr_matrix((len(indices), 1)))), np.zeros(len(indices)), np.zeros(len(indices)))
    I = sparse.eye(d, format='csr')
    column = sparse.csr_matrix(-np.ones((d, 1)))
    rows(sparse.vstack((sparse.hstack((I, column)), sparse.hstack((-I, column)))), np.full(2*d, -np.inf), np.zeros(2*d))
    active = set()
    def add(words):
        fresh = sorted(set(map(int, words))-active)
        if not fresh:
            return
        if set(fresh) & set(zeros):
            raise ValueError('good zero cannot be excluded')
        _, F = features(fresh, n)
        rows(sparse.hstack((sparse.csr_matrix(F), sparse.csr_matrix((len(fresh), 1)))), np.ones(len(fresh)), np.full(len(fresh), np.inf))
        active.update(fresh)
        known.update(fresh)
    add(known)
    # A checked but not necessarily feasible start:95new cuts may reject it.
    start = np.r_[np.clip(seed, -cap, cap), min(cap, float(np.max(np.abs(seed))))]
    check(h.setSolution(d+1, np.arange(d+1, dtype=np.int32), start))
    integer_mode = False
    for iteration in range(128):
        remaining = deadline-time.monotonic()
        if remaining < 3:
            break
        time_slice = min(60 if not integer_mode else 70, remaining-2)
        # getRunTime is cumulative, but the run limit is per call in the
        # installed API. Adding cumulative time enlarged a70s slice to113s.
        check(h.setOptionValue('time_limit', time_slice))
        started = time.monotonic()
        run_status = h.run()
        status, info, solution = h.getModelStatus(), h.getInfo(), h.getSolution()
        row = dict(iteration=iteration, integer_mode=integer_mode, solver_status=int(status),
                   solver_message=h.modelStatusToString(status), run_status=int(run_status),
                   active_rows=len(active), simplex_iterations=int(info.simplex_iteration_count),
                   ipm_iterations=int(info.ipm_iteration_count), runtime=time.monotonic()-started,
                   primal_solution_status=int(info.primal_solution_status),
                   primal_feasible=int(info.primal_solution_status) == int(hs.SolutionStatus.kSolutionStatusFeasible),
                   solution_value_valid=bool(solution.value_valid),
                   max_solver_primal_infeasibility=float(info.max_primal_infeasibility) if np.isfinite(info.max_primal_infeasibility) else None)
        result['trace'].append(row)
        if solution.value_valid:
            # Save diagnostics before interpreting a solver status. Tiny
            # postsolve residuals can disagree with a strict feasibility
            # flag;only the explicit row replay below may accept an LP.
            result['last_available_solver_coefficients'] = list(map(float, solution.col_value[:d]))
        if not solution.value_valid or (integer_mode and not row['primal_feasible']):
            save()
            if status == hs.HighsModelStatus.kInfeasible:
                result['status'] = 'solver_fixed_native_cap_infeasible_NO_external_certificate'
            # IPM has no hot-start continuation; do not restart an identical
            # unresolved IPM. An incremental simplex basis can continue.
            if integer_mode or not h.getBasis().valid or status != hs.HighsModelStatus.kTimeLimit:
                break
            check(h.setOptionValue('solver', 'simplex'))
            continue
        point = np.asarray(solution.col_value[:d])
        if integer_mode:
            point = np.rint(point).astype(np.int64)
        tolerance = 0 if integer_mode else 1e-6
        _, F = features(sorted(active), n)
        retained_energies = F.astype(np.int64)@point
        row.update(explicit_zero_residual=float(np.max(np.abs(Z@point), initial=0)),
                   explicit_minimum_retained_energy=float(np.min(retained_energies)) if len(retained_energies) else float('inf'))
        if row['explicit_zero_residual'] > tolerance or np.max(np.abs(point), initial=0) > cap+tolerance or np.any(retained_energies < 1-tolerance):
            row['explicit_candidate_rejected'] = True
            save()
            break
        near = near_energies(point, n, zeros)
        bad = invalid & (near < 1-tolerance)
        row.update(maxQ=float(np.max(np.abs(point))), radius_two_violations=int(np.sum(bad)))
        result['last_numeric_coefficients'] = point.tolist()
        if np.any(bad):
            fresh = choose_rows(W, near, invalid, active)
            if not fresh:
                raise ValueError('violated neighborhood supplied no new word')
            add(fresh)
            row['new_radius_two_cuts'] = len(fresh)
            if not integer_mode:
                check(h.setOptionValue('solver', 'simplex'))
            save()
            continue
        row['all_radius_two_words_checked'] = True
        if not integer_mode:
            result.update(status='continuous_all_radius_two_feasible_NOT_integer_or_global', numeric_coefficients=point.tolist())
            save()
            if continuous_only:
                result['continuous_only_requested']=True
                result['LP_invalid_words']=sorted(known)
                save()
                return result
            check(h.changeColsIntegrality(d, np.arange(d, dtype=np.int32), np.ones(d, dtype=np.uint8)))
            check(h.changeColCost(d, 0.))
            check(h.setOptionValue('solver', 'choose'))
            check(h.setSolution(d, np.arange(d, dtype=np.int32), np.rint(point)))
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
            add([word])
            save()
            continue
        result.update(status='integer_native_neighborhood_point_REQUIRES_exact_global_proof', coefficients=list(candidate), maxQ=max(map(abs, candidate)))
        save()
        return result
    if result['status'] != 'solver_fixed_native_cap_infeasible_NO_external_certificate':
        result['status'] = 'direct_native_separation_unresolved_NOT_infeasibility'
    save()
    return result
