#!/usr/bin/env python3
"""Independently audit and lexicographically polish one constructive radix chart.

Research outputs only. A continuous coefficient LP precedes the integer phase;
integer objectives are max|Q|, nnz, L1, in that order. Full-cube inequalities
are streamed, never materialized. Every retained certificate is integer-audited
on the entire cube, including coverage of every semantic unit pair. Feasibility
is known at entry; this is not a radix feasibility search or a recurrence proof.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import (
    atomic_json, common_denominator_candidates, features, score, separate,
    side_residues, thresholds,
)
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def audited_source(record):
    """Do not trust the constructive census or its stored zero images blindly."""
    audit = verify_affine_leaf(record)
    if sorted(audit['all_zero_words']) != sorted(record['expected_raw_zero_words']):
        raise ValueError('full-cube zero set differs from constructive pullback')
    return audit


def semantic_transversal(audit):
    # Independent full-cube audit provides one real zero for EVERY semantic pair.
    return sorted(int(word) for _semantic, word in audit['witnesses'])


def polish(record, output, *, timeout=60, seed=0, lp_only=False):
    import gurobipy as gp

    started = time.monotonic()
    source_audit = audited_source(record)
    p, target = int(record['modulus']), int(record['target'])
    nl = len(record['left_basis'])
    width = nl + len(record['right_basis'])
    lv = (side_residues(record['left_basis'], p) + record.get('left_offset', 0)) % p
    rv = (side_residues(record['right_basis'], p) + record.get('right_offset', 0)) % p
    incumbent = tuple(map(int, record['coefficients']))
    audit = source_audit
    selected = semantic_transversal(audit)
    _, zero_features = features(selected, width)
    report = dict(format='cryptoqubo.chart-exchange-probe.v1', status='running',
                  modulus=p, source_chart_id=record['chart_id'],
                  constructive_score=score(incumbent), source_verification=source_audit,
                  selected_words=selected, attempts=[], certificates=[],
                  public_catalog_mutated=False, full_feature_matrix_materialized=False,
                  coefficient_priority=['max_abs', 'nnz', 'L1'],
                  lp_only=lp_only,
                  uniform_width_recurrence_proved=False)
    deadline = time.monotonic() + timeout

    def checkpoint():
        row = dict(record)
        row.update(coefficients=incumbent, score=score(incumbent), verification=audit,
                   exact_full_new_cube_audited=True,
                   expected_raw_zero_words=audit['all_zero_words'],
                   constructive_proof_scope='initial pre-polish coefficient vector only',
                   current_certificate_proof='independent full-cube integer audit',
                   global_coefficient_optimality_proved=False)
        report.update(certificates=[row], score=score(incumbent),
                      seconds=time.monotonic() - started)
        atomic_json(output, report)

    checkpoint()
    env = gp.Env(empty=True)
    env.setParam('OutputFlag', 0)
    env.setParam('ThreadLimit', 1)
    env.start()
    try:
        shared_rows = set()
        for integer in ((False,) if lp_only else (False, True)):
            phase_end = deadline if integer or lp_only else min(deadline, time.monotonic() + timeout * .4)
            model = gp.Model('constructive_radix_coefficient_polish', env=env)
            try:
                model.Params.OutputFlag = 0
                model.Params.Threads = 1
                model.Params.Method = 1
                model.Params.SoftMemLimit = 2
                model.Params.FeasibilityTol = 1e-9
                model.Params.IntFeasTol = 1e-9
                model.Params.Seed = seed
                bound = score(incumbent)[0]
                q = model.addMVar(len(incumbent), lb=-bound, ub=bound,
                                 vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                maximum = model.addVar(lb=0, ub=bound,
                                       vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                model.addConstr(q <= maximum)
                model.addConstr(q >= -maximum)
                model.addMConstr(zero_features.astype(float), q, gp.GRB.EQUAL,
                                 np.zeros(len(selected)))
                if integer:
                    present = model.addMVar(len(incumbent), vtype=gp.GRB.BINARY)
                    absolute = model.addMVar(len(incumbent), lb=0, ub=bound)
                    model.addConstr(q <= bound * present)
                    model.addConstr(q >= -bound * present)
                    model.addConstr(absolute >= q)
                    model.addConstr(absolute >= -q)
                    model.setObjectiveN(maximum, 0, priority=3, abstol=0, reltol=0)
                    model.setObjectiveN(present.sum(), 1, priority=2, abstol=0, reltol=0)
                    model.setObjectiveN(absolute.sum(), 2, priority=1, abstol=0, reltol=0)
                    q.Start = incumbent
                    maximum.Start = bound
                    present.Start = [int(value != 0) for value in incumbent]
                    absolute.Start = [abs(value) for value in incumbent]
                else:
                    model.setObjective(maximum, gp.GRB.MINIMIZE)
                active = set()

                def add_rows(words):
                    new = sorted(set(map(int, words)) - active)
                    if not new:
                        return 0
                    active.update(new)
                    shared_rows.update(new)
                    _, matrix = features(new, width)
                    rhs = thresholds(new, lv, rv, nl, p, target)
                    model.addMConstr(matrix.astype(float), q, gp.GRB.GREATER_EQUAL,
                                     rhs.astype(float))
                    return len(new)

                add_rows(shared_rows.copy())
                add_rows(np.linspace(0, (1 << width) - 1,
                                     min(2048, 1 << width), dtype=np.uint64))
                attempt = dict(integer=integer, status='unknown', rounds=0)
                while time.monotonic() < phase_end:
                    remaining = phase_end - time.monotonic()
                    audit_reserve = 4 if width >= 20 else 1
                    if remaining <= audit_reserve:
                        break
                    model.Params.TimeLimit = max(.01, remaining - audit_reserve)
                    model.optimize()
                    attempt.update(solver_status=int(model.Status), active_rows=len(active))
                    if model.Status == gp.GRB.INFEASIBLE:
                        raise AssertionError('coefficient model excluded its audited feasible source')
                    if not model.SolCount:
                        break
                    values = np.asarray(q.X)
                    bad, fractional_audit = separate(values, lv, rv, p, target,
                        chunk=4096, batch=1024, deadline=phase_end)
                    if bad is None:
                        attempt['status'] = 'separation_timeout'
                        break
                    if bad:
                        if not add_rows(bad):
                            attempt['status'] = 'numeric_stall'
                            break
                        attempt['rounds'] += 1
                        checkpoint()
                        continue
                    attempt.update(continuous_maximum=float(maximum.X),
                                   continuous_coefficients=values.tolist())
                    candidates = ([tuple(int(round(x)) for x in values)] if integer else
                        common_denominator_candidates(values, zero_features,
                            maximum=score(incumbent)[0], denominator_limit=256))
                    integer_point_audited = False
                    for candidate in candidates:
                        if not integer and score(candidate) >= score(incumbent):
                            continue
                        _bad, candidate_audit = separate(candidate, lv, rv, p, target,
                            chunk=4096, exact=True, deadline=phase_end)
                        if candidate_audit['status'] == 'verified':
                            integer_point_audited = integer
                            if candidate_audit['covered_semantics'] != source_audit['covered_semantics']:
                                raise AssertionError('coefficient polish lost a semantic group')
                            if score(candidate) < score(incumbent):
                                incumbent, audit = candidate, candidate_audit
                                print(json.dumps(dict(event='verified_improvement', modulus=p,
                                    chart_id=record['chart_id'], integer=integer,
                                    score=score(incumbent))), flush=True)
                                checkpoint()
                        if time.monotonic() >= phase_end:
                            break
                    attempt['status'] = 'integer_cube_feasible' if integer else 'lp_cube_feasible'
                    # A partial-row optimum becomes an optimum for this fixed
                    # transversal only after its optimum passes the WHOLE cube.
                    # It is never a global optimum across charts/transversals.
                    attempt['fixed_transversal_lex_optimal'] = bool(integer_point_audited and
                        model.Status == gp.GRB.OPTIMAL and score(tuple(int(round(x)) for x in values)) == score(incumbent))
                    break
                report['attempts'].append(attempt)
                checkpoint()
            finally:
                model.dispose()
    finally:
        env.dispose()
    report['status'] = 'complete'
    report['improved_over_constructive'] = score(incumbent) < tuple(report['constructive_score'])
    checkpoint()
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census', type=Path)
    parser.add_argument('--index', type=int, default=0)
    parser.add_argument('--timeout', type=float, default=60)
    parser.add_argument('--seed', type=int, default=0)
    parser.add_argument('--lp-only', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.timeout <= 0:
        parser.error('positive finite time budget required')
    census = json.loads(args.census.read_text(encoding='utf-8'))
    if census.get('format') != 'cryptoqubo.integer-radix-rechart-census.v1':
        parser.error('constructive census required')
    if not 0 <= args.index < len(census['retained_candidates']):
        parser.error('candidate index out of range')
    row = polish(census['retained_candidates'][args.index], args.output,
                 timeout=args.timeout, seed=args.seed, lp_only=args.lp_only)
    print(json.dumps({key: row[key] for key in ('status', 'modulus', 'score', 'seconds')}), flush=True)


if __name__ == '__main__':
    main()
