"""Exact SAT/LP feasibility of redundant trace digits, with no coefficient cap.

Choose one valid zero per input fibre, rather than forcing all representatives
to zero. Every learned clause has an independently checked integer Farkas
certificate. Numerical infeasibility, deadlines and unrecovered rays never
become UNSAT claims. Selectors belong to the search, not the resulting QUBO.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.search_dyadic_sat_lp_any import (
    recover_farkas_conflict, selection_cnf, verify_farkas_conflict, verify_rup_proof,
)
from scripts.search_trace_radix_coordinate_cells import coordinate_case, verify_trial
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def descriptor(case):
    return dict(exponent=case['problem']['exponent'],
                radix=list(case['radix']), shifts=list(case['shifts']))


def case_digest(case):
    payload = json.dumps(descriptor(case), sort_keys=True, separators=(',', ':')).encode()
    return hashlib.sha256(payload + case['integerF'].tobytes() + case['valid'].tobytes()).hexdigest()


def shrink_conflict(case, proof, env, *, seconds=1., maximum_trials=40):
    """Seek a smaller necessary zero set, re-certifying it exactly at the end.

    Numeric removal tests suggest a core but never justify a learned clause.
    Only the final integer Farkas identity authorizes the stronger cut. On
    any unresolved/reconstruction failure, retain the original checked cut.
    """
    import gurobipy as gp
    if not 0 < seconds <= 5 or not 1 <= maximum_trials <= 40:
        raise ValueError('finite core-shrink budget required')
    matrix = case['integerF']; bounds = (~case['valid']).astype(np.int64)
    verify_farkas_conflict(matrix, bounds, matrix, proof)
    selected = np.asarray(proof['zero_rows'], dtype=np.int64)
    started = time.monotonic(); deadline = started+seconds
    active = set(range(len(selected))); attempts = 0; recovered = None
    with gp.Model('trace_digit_exact_core_shrink', env=env) as model:
        model.Params.Threads = 1; model.Params.SoftMemLimit = 1
        model.Params.Method = 1; model.Params.FeasibilityTol = 1e-9
        model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
        q = model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
        gap = model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, bounds.astype(float))
        equalities = model.addMConstr(matrix[selected].astype(float), q, gp.GRB.EQUAL,
                                      np.zeros(len(selected)))
        model.setObjective(0); model.update()
        eq_scalars = equalities.tolist(); q_scalars = q.tolist()
        order = sorted(active, key=lambda i: (abs(proof['zero_weights'][i]), int(selected[i])))

        def switch(i, enabled):
            row = matrix[selected[i]]
            for j in np.flatnonzero(row):
                model.chgCoeff(eq_scalars[i], q_scalars[j], float(row[j]) if enabled else 0.)

        for i in order:
            if time.monotonic() >= deadline-.03 or attempts >= maximum_trials or len(active) <= 2:
                break
            switch(i, False)
            model.Params.TimeLimit = min(.3, max(.01, deadline-time.monotonic()))
            model.optimize(); attempts += 1
            if model.Status == gp.GRB.INFEASIBLE:
                active.remove(i)
            else:
                switch(i, True)
        if time.monotonic() < deadline and len(active) < len(selected):
            model.Params.TimeLimit = min(.5, max(.01, deadline-time.monotonic()))
            model.optimize()
            if model.Status == gp.GRB.INFEASIBLE:
                recovered = recover_farkas_conflict(matrix, bounds, matrix, selected,
                                                    gap.FarkasDual, equalities.FarkasDual)
    if recovered is not None and len(recovered['zero_rows']) < len(proof['zero_rows']):
        # This second audit explicitly includes the original, unmodified
        # semantic rows; disabled equalities must have zero ray multiplier.
        verify_farkas_conflict(matrix, bounds, matrix, recovered)
        chosen = recovered
    else:
        chosen = proof
    return chosen, dict(before_zero_rows=len(proof['zero_rows']),
                        after_zero_rows=len(chosen['zero_rows']), removal_LPs=attempts,
                        seconds=time.monotonic()-started,
                        stronger_cut_independently_certified=chosen is not proof)


def verify_record(record):
    """Replay all pruning and any terminal decision independently of Gurobi."""
    case = coordinate_case(record['exponent'], record['radix'], record['shifts'])
    if case_digest(case) != record['case_sha256']:
        raise ValueError('trace-coordinate identity mismatch')
    matrix = case['integerF']; bounds = (~case['valid']).astype(np.int64)
    variables, clauses = selection_cnf(case['groups'])
    for conflict in record['exact_Farkas_conflicts']:
        contradiction = verify_farkas_conflict(matrix, bounds, matrix, conflict)
        if contradiction != conflict['strict_integer_contradiction']:
            raise ValueError('incorrect strict contradiction')
        expected = [-variables[row] for row in conflict['zero_rows']]
        if conflict['learned_clause'] != expected:
            raise ValueError('incorrect semantic conflict clause')
        clauses.append(expected)
    negative = record['status'] == 'exact_fixed_coordinate_ANY_infeasible'
    if negative:
        verify_rup_proof(clauses, record['SAT_proof_RUP_lines'])
    leaf = record.get('best_certificate')
    if leaf:
        verify_shared_leaf(leaf)
        if tuple(leaf['correction_radix']) != tuple(record['radix']):
            raise ValueError('positive certificate belongs to another radix')
        if tuple(leaf['correction_shifts']) != tuple(record['shifts']):
            raise ValueError('positive certificate belongs to another affine shift')
    return dict(all_integer_conflicts_replayed=True,
                conflict_count=len(record['exact_Farkas_conflicts']),
                scoped_negative_verified=negative, complete_leaf_verified=bool(leaf))


def run(exponent, radix, shifts, output, *, seconds=60, maximum_lps=10000,
        shrink_seconds=0, seed_report=None):
    import gurobipy as gp
    from pysat.solvers import Solver

    if not 1 <= seconds <= 120 or not 1 <= maximum_lps <= 10000 or not 0 <= shrink_seconds <= 1:
        raise ValueError('finite 120-second / 10000-LP bound required')
    started = time.monotonic(); deadline = started + seconds
    case = coordinate_case(exponent, radix, shifts)
    matrix = case['integerF']; bounds = (~case['valid']).astype(np.int64)
    variables, clauses = selection_cnf(case['groups'])
    preferred = case.get('known_cell_words')
    if preferred is None:
        preferred = [int(min(group, key=lambda w: (int(w).bit_count(), int(w))))
                     for group in case['groups']]
    preferred = set(map(int, preferred))
    learned = []; proof = []; leaf = None; counts = {}; unresolved = None; shrinks = []
    if seed_report is not None:
        seed = json.loads(Path(seed_report).read_text())
        if seed.get('case_sha256') != case_digest(case):
            raise ValueError('seed conflicts belong to another coordinate case')
        verify_record(seed)
        learned = list(seed['exact_Farkas_conflicts'])
    seed_conflicts = len(learned)
    iterations = 0; sat_seconds = lp_seconds = exact_seconds = 0.
    reason = 'deadline'; last_checkpoint = started

    def report(status='unresolved'):
        return dict(format='cryptoqubo.trace-digit-exact-ANY.v1', **descriptor(case),
                    modulus=1 << exponent, case_sha256=case_digest(case), status=status,
                    stop_reason=reason, unit_groups=len(case['groups']),
                    selector_variables=len(variables), selectors_are_QUBO_auxiliaries=False,
                    coefficient_envelope=None, LPs_solved=iterations,
                    seed_conflicts_loaded=seed_conflicts,
                    numeric_LP_status_counts=counts, exact_Farkas_conflicts=learned,
                    exact_core_shrink_records=shrinks,
                    SAT_proof_RUP_lines=proof, best_certificate=leaf,
                    unresolved_numeric_ray=unresolved, SAT_seconds=sat_seconds,
                    LP_seconds=lp_seconds, certificate_seconds=exact_seconds,
                    seconds=time.monotonic()-started,
                    global_infeasibility_proved=False, uniform_linear_recurrence_proved=False,
                    public_catalog_mutated=False,
                    scope='Fixed trace digit radix and affine shift; ANY zero per input fibre. '
                          'No Sidon condition, coefficient envelope, or hidden QUBO auxiliaries.')

    with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as master:
        for conflict in learned:
            master.add_clause(conflict['learned_clause'])
        master.set_phases([var if row in preferred else -var for row, var in variables.items()])
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
            with gp.Model('trace_digit_unbounded_separator', env=env) as model:
                model.Params.Threads = 1; model.Params.SoftMemLimit = 1
                model.Params.Method = 1; model.Params.FeasibilityTol = 1e-9
                model.Params.InfUnbdInfo = 1; model.Params.DualReductions = 0
                q = model.addMVar(matrix.shape[1], lb=-gp.GRB.INFINITY)
                gap = model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL, bounds.astype(float))
                selected = np.asarray([group[0] for group in case['groups']], dtype=np.int64)
                equalities = model.addMConstr(matrix[selected].astype(float), q, gp.GRB.EQUAL,
                                              np.zeros(len(selected)))
                model.setObjective(0); model.update()
                eq_scalars = equalities.tolist(); q_scalars = q.tolist()
                while time.monotonic() < deadline and iterations < maximum_lps:
                    before = time.monotonic(); master.conf_budget(10000)
                    state = master.solve_limited(); sat_seconds += time.monotonic()-before
                    if state is None:
                        continue
                    if state is False:
                        proof = master.get_proof() or []; reason = 'SAT_solver_UNSAT'
                        break
                    positives = {v for v in master.get_model() if v > 0}
                    chosen = []
                    for group in case['groups']:
                        rows = [int(row) for row in group if variables[int(row)] in positives]
                        if len(rows) != 1:
                            raise AssertionError('SAT master violated exact-one fibre selection')
                        chosen.append(rows[0])
                    chosen = np.asarray(chosen, dtype=np.int64)
                    for i in np.flatnonzero(chosen != selected):
                        old, new = matrix[selected[i]], matrix[chosen[i]]
                        for j in np.flatnonzero(old != new):
                            model.chgCoeff(eq_scalars[i], q_scalars[j], float(new[j]))
                    selected = chosen
                    if deadline-time.monotonic() <= .05:
                        break
                    model.Params.TimeLimit = min(1., deadline-time.monotonic())
                    before = time.monotonic(); model.optimize()
                    lp_seconds += time.monotonic()-before; iterations += 1
                    key = str(int(model.Status)); counts[key] = counts.get(key, 0)+1
                    if model.Status == gp.GRB.INFEASIBLE:
                        before = time.monotonic()
                        conflict = recover_farkas_conflict(matrix, bounds, matrix, selected,
                                                           gap.FarkasDual, equalities.FarkasDual)
                        exact_seconds += time.monotonic()-before
                        if conflict is None:
                            unresolved = dict(selected_rows=list(map(int, selected)),
                                              gap_dual=list(map(float, gap.FarkasDual)),
                                              zero_dual=list(map(float, equalities.FarkasDual)))
                            reason = 'numeric_infeasibility_without_exact_ray'; break
                        if shrink_seconds and deadline-time.monotonic() > .1:
                            conflict, shrink = shrink_conflict(case, conflict, env,
                                seconds=min(shrink_seconds, deadline-time.monotonic()))
                            shrink['iteration'] = iterations; shrinks.append(shrink)
                        conflict['learned_clause'] = [-variables[row] for row in conflict['zero_rows']]
                        conflict['iteration'] = iterations
                        master.add_clause(conflict['learned_clause']); learned.append(conflict)
                    elif model.SolCount:
                        zero_matrix = matrix[np.abs(case['F'] @ q.X) < 1e-6]
                        for trial in common_denominator_candidates(q.X, zero_matrix,
                                                                 maximum=4096, denominator_limit=256):
                            leaf = verify_trial(case, trial, deadline)
                            if leaf is not None:
                                break
                        reason = 'verified_integer_leaf' if leaf else 'numeric_positive_without_integer_recovery'
                        break
                    else:
                        reason = 'unresolved_LP_status'; break
                    if time.monotonic()-last_checkpoint > 5:
                        atomic_json(output, report()); last_checkpoint = time.monotonic()
                        print(dict(LPs=iterations, exact_conflicts=len(learned),
                                   SAT_seconds=sat_seconds, LP_seconds=lp_seconds,
                                   certificate_seconds=exact_seconds), flush=True)
                else:
                    reason = 'LP_limit' if iterations >= maximum_lps else 'deadline'

    status = 'verified_integer_leaf' if leaf else 'unresolved'
    if reason == 'SAT_solver_UNSAT':
        try:
            verify_rup_proof(clauses+[c['learned_clause'] for c in learned], proof)
            status = 'exact_fixed_coordinate_ANY_infeasible'
        except ValueError as error:
            reason = 'UNSAT_without_verified_RUP: '+str(error)
    result = report(status)
    result['independent_replay'] = verify_record(result)
    atomic_json(output, result)
    print({k: result[k] for k in ('status', 'stop_reason', 'LPs_solved', 'seconds')}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exponent', type=int, required=True)
    parser.add_argument('--radix', required=True)
    parser.add_argument('--shifts', required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--maximum-lps', type=int, default=10000)
    parser.add_argument('--shrink-seconds', type=float, default=0)
    parser.add_argument('--seed-report', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.exponent, tuple(map(int, args.radix.split(','))),
        tuple(map(int, args.shifts.split(','))), args.output,
        seconds=args.seconds, maximum_lps=args.maximum_lps, shrink_seconds=args.shrink_seconds,
        seed_report=args.seed_report)
