#!/usr/bin/env python3
"""Jointly repair a few square fibers and their already-covered context.

Choose semantic representatives and real quadratic coefficients together in
a small restricted selector MILP. Arithmetic negation partners and LP Farkas
weights prioritize which covered fibers to release. Unchanged covered fibers
stay fixed. Global inequality separation and independent integer auditing are
mandatory; a restricted rejection or timeout is not general infeasibility.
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
    sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.probe_partial_square_chart_completion import (
    real_partial_table,missing_chart_domains,covered_witness_alternatives,blocking_covered_fibers)
from scripts.probe_square_chart_exchanges import separated_lp,integer_chart
from scripts.probe_partial_square_affine_lift import verified_candidate


def released_context(p,missing,blockers,limit=6,mode='hybrid'):
    if mode not in ('negation','farkas','hybrid') or limit < 1:
        raise ValueError('a positive context limit and supported release mode required')
    missing = set(missing)
    mates = [(-index) % p for index in sorted(missing)] if mode != 'farkas' else []
    ranked = [*mates,*(blockers if mode != 'negation' else ())]
    return tuple(dict.fromkeys(index for index in ranked if index not in missing))[:limit]


def selector_domains(groups,selected,energy,missing,released,choices=4):
    if choices < 2 or set(missing) & set(released):
        raise ValueError('at least two choices and disjoint missing/covered groups required')
    domains = {}
    for group in missing:
        domains[group] = tuple(sorted(map(int,groups[group]),
            key=lambda word:(energy[word],(word^selected[group]).bit_count(),word))[:choices])
    for group in released:
        alternatives = covered_witness_alternatives(groups[group],selected[group],energy,choices-1,
            zero_tolerance=1e-7)
        domains[group] = (selected[group],*alternatives)
    return domains


def main():
    import gurobipy as gp
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--max-seconds',type=float,default=120)
    parser.add_argument('--selector-seconds',type=float,default=65)
    parser.add_argument('--norm-seconds',type=float,default=25)
    parser.add_argument('--integer-seconds',type=float,default=10)
    parser.add_argument('--maximum-released',type=int,default=6)
    parser.add_argument('--choices',type=int,default=4)
    parser.add_argument('--release-mode',choices=('negation','farkas','hybrid'),default='hybrid')
    parser.add_argument('--force-selector-repair',action='store_true',
                        help='exercise the joint-selector path even if the root chart is feasible, for controls')
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if (min(args.max_seconds,args.selector_seconds,args.norm_seconds,args.maximum_released,args.threads) <= 0
        or args.choices < 2 or args.maximum_released > 8 or args.choices > 8
        or args.integer_seconds < 0 or not np.all(np.isfinite(
            [args.max_seconds,args.selector_seconds,args.norm_seconds,args.integer_seconds]))):
        parser.error('finite budgets, <=8 released fibers and 2..8 choices required')
    payload = json.loads(args.input.read_text())
    rows = [(row,row.get('best_lift_point') or row.get('best_point')) for row in payload['records']]
    rows = [(row,point) for row,point in rows if point]
    if not rows:
        raise ValueError('a retained globally separated partial square point is required')
    row,point = min(rows,key=lambda pair:-pair[1]['approximately_zero_fibers'])
    p,left,right = payload['modulus'],row['input_basis'],row['output_basis']
    auxiliary = int(point.get('auxiliary_bits',0))
    _bits,matrix,margins,groups,_base,energy = real_partial_table(p,left,right,point)
    selected,missing,_domains = missing_chart_domains(groups,energy,args.choices,1e-7)
    if not 1 <= len(missing) <= 6:
        raise ValueError('this targeted repair needs one to six missing fibers')
    started = time.monotonic()
    deadline = started+args.max_seconds
    active = set(map(int,np.flatnonzero(np.abs(energy) <= 1e-7)))
    invalid = np.flatnonzero(margins == 1)
    active.update(map(int,invalid[np.argsort(energy[invalid])[:128]]))
    active.update(map(int,np.linspace(0,len(matrix)-1,min(2048,len(matrix)))))
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,status='running',
        exhaustive=False,coefficient_cap=10000,missing_input_residues=missing,
        scope='bounded sampled selector repair with selected covered context, not global feasibility',
        records=[],certificates=[])
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=auxiliary)
    report['records'].append(record)
    atomic_json(args.output,report)
    blockers = ()
    real_values = None
    chosen = selected
    with gp.Model('square_residual_farkas_diagnostic') as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = args.threads
        model.Params.Method = 1
        model.Params.InfUnbdInfo = 1
        model.Params.DualReductions = 0
        model.Params.FeasibilityTol = 1e-9
        model.Params.SoftMemLimit = 3
        q = model.addMVar(matrix.shape[1],lb=-10000,ub=10000)
        rows = sorted(active)
        model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
        equations = [model.addConstr(matrix[word].astype(float) @ q == 0) for word in selected]
        model.setObjective(0)
        diagnostic = separated_lp(model,q,matrix,margins,active,min(deadline,time.monotonic()+5))
        record['fixed_root_diagnostic'] = diagnostic
        if diagnostic['lp_status'] == gp.GRB.INFEASIBLE:
            blockers = blocking_covered_fibers([float(eq.FarkasDual) for eq in equations],missing,p)
        if diagnostic['full_cube_feasible'] and not args.force_selector_repair:
            real_values = np.asarray(q.X)
    released = released_context(p,missing,blockers,args.maximum_released,args.release_mode)
    domains = selector_domains(groups,selected,energy,missing,released,args.choices)
    record.update(farkas_ranked_fibers=blockers,released_fibers=released,
        candidate_domains={str(group):words for group,words in domains.items()},
        selectors=sum(len(words) for words in domains.values()))
    atomic_json(args.output,report)
    if real_values is None:
        with gp.Model('square_residual_joint_selector_repair') as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = args.threads
            model.Params.MIPFocus = 1
            model.Params.SolutionLimit = 1
            model.Params.FeasibilityTol = 1e-9
            model.Params.IntFeasTol = 1e-9
            model.Params.SoftMemLimit = 3
            q = model.addMVar(matrix.shape[1],lb=-10000,ub=10000)
            rows = sorted(active)
            model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
            for group,word in enumerate(selected):
                if group not in domains:
                    model.addConstr(matrix[word].astype(float) @ q == 0)
            selectors = {}
            for group,words in domains.items():
                choose = model.addMVar(len(words),vtype=gp.GRB.BINARY)
                model.addConstr(choose.sum() == 1)
                for index,word in enumerate(words):
                    model.addGenConstrIndicator(choose[index],True,matrix[word].astype(float) @ q == 0)
                selectors[group] = choose
            model.setObjective(0)
            repair = separated_lp(model,q,matrix,margins,active,
                min(deadline,time.monotonic()+args.selector_seconds))
            record['joint_selector_repair'] = repair
            if repair['full_cube_feasible']:
                real_values = np.asarray(q.X)
                chosen = list(selected)
                for group,choose in selectors.items():
                    chosen[group] = domains[group][int(np.argmax(choose.X))]
                chosen = tuple(chosen)
                if np.max(np.abs(matrix[list(chosen)] @ real_values)) > 1e-6:
                    real_values = None
    if real_values is not None and time.monotonic() < deadline:
        with gp.Model('square_residual_complete_chart_norm') as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = args.threads
            model.Params.Method = 1
            model.Params.SoftMemLimit = 3
            model.Params.FeasibilityTol = 1e-9
            q = model.addMVar(matrix.shape[1],lb=-10000,ub=10000)
            maximum = model.addVar(lb=0,ub=10000)
            model.addConstr(q <= maximum)
            model.addConstr(q >= -maximum)
            rows = sorted(active)
            model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
            model.addMConstr(matrix[list(chosen)].astype(float),q,gp.GRB.EQUAL,np.zeros(p))
            model.setObjective(maximum,gp.GRB.MINIMIZE)
            record['norm_polish'] = separated_lp(model,q,matrix,margins,active,
                min(deadline,time.monotonic()+args.norm_seconds))
            if record['norm_polish']['full_cube_feasible']:
                values = np.asarray(q.X)
                if np.max(np.abs(matrix[list(chosen)] @ values)) <= 1e-6:
                    real_values = values
        repaired_energy = matrix @ real_values
        minima = [float(repaired_energy[group].min()) for group in groups]
        record['best_lift_point'] = dict(original_variables=len(left)+len(right),auxiliary_bits=auxiliary,
            continuous_coefficients=real_values.tolist(),selected_words=chosen,
            fiber_minima=minima,approximately_zero_fibers=p,full_cube_separated=True)
        atomic_json(args.output,report)
        for candidate in common_denominator_candidates(real_values,matrix[list(chosen)],
                denominator_limit=1024,maximum=10000):
            certificate = verified_candidate(p,left,right,candidate,auxiliary,
                'small residual/context selector repair with all coefficients free')
            if certificate:
                report['certificates'].append(certificate)
                break
            if time.monotonic() >= deadline:
                break
        for scale,radius in ((1,1),(1.5,1),(1.5,2),(2,1),(2,2)):
            if args.integer_seconds <= 0 or time.monotonic() >= deadline:
                break
            cap = min(10000,int(np.ceil(scale*np.max(np.abs(real_values))))+radius)
            cap = min(cap,min((c['max_abs_coefficient'] for c in report['certificates']),default=10001)-1)
            try:
                coefficients,status,_rows = integer_chart(matrix,margins,chosen,scale*real_values,
                    cap,min(args.integer_seconds,deadline-time.monotonic()),args.threads,active,
                    coefficient_radius=radius)
            except ValueError:
                continue
            record.setdefault('integer_neighborhoods',[]).append(dict(scale=scale,radius=radius,cap=cap,status=status))
            if coefficients is not None:
                certificate = verified_candidate(p,left,right,coefficients,auxiliary,
                    'residual/context selector repair plus bounded integer recovery')
                if certificate:
                    report['certificates'].append(certificate)
                    break
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
