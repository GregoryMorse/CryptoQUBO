#!/usr/bin/env python3
"""Reduce a partial square separator's norm before a finite state repair.

Preserve only the already-covered zero witnesses, not nonzero representatives
of missing fibers. Re-separate the whole cube and recover exact integer
coefficients. Partial formulas remain research checkpoints, never SAT leaves.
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
from scripts.probe_partial_square_chart_completion import real_partial_table
from scripts.probe_partial_square_affine_lift import verified_candidate
from scripts.probe_square_chart_exchanges import separated_lp,integer_chart


def partial_integer_point(matrix,margins,groups,coefficients,auxiliary):
    values = np.asarray(coefficients)
    if (values.shape != (matrix.shape[1],) or not np.all(np.isfinite(values))
        or not np.all(values == np.rint(values)) or np.max(np.abs(values)) > 10**6):
        raise ValueError('safe exact integer partial coefficients are required')
    values = values.astype(np.int64)
    energy = matrix @ values
    if np.any(energy < margins):
        raise ValueError('partial integer point failed complete-cube separation')
    selected = tuple(int(group[np.argmin(energy[group])]) for group in groups)
    minima = tuple(int(energy[word]) for word in selected)
    return dict(auxiliary_bits=auxiliary,continuous_coefficients=values.tolist(),
        selected_words=selected,fiber_minima=minima,
        approximately_zero_fibers=sum(value == 0 for value in minima),
        full_cube_separated=True,exact_integer_partial=True)


def main():
    import gurobipy as gp
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--max-seconds',type=float,default=75)
    parser.add_argument('--lp-seconds',type=float,default=25)
    parser.add_argument('--integer-seconds',type=float,default=8)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if (min(args.max_seconds,args.lp_seconds,args.threads) <= 0 or args.integer_seconds < 0
        or not np.all(np.isfinite([args.max_seconds,args.lp_seconds,args.integer_seconds]))):
        parser.error('finite positive budgets required')
    payload = json.loads(args.input.read_text())
    candidates = [(row,row.get('best_lift_point') or row.get('best_point')) for row in payload['records']]
    candidates = [(row,point) for row,point in candidates if point]
    if not candidates:
        raise ValueError('a retained partial point is required')
    row,point = min(candidates,key=lambda pair:-pair[1]['approximately_zero_fibers'])
    p,left,right = payload['modulus'],row['input_basis'],row['output_basis']
    auxiliary = int(point.get('auxiliary_bits',0))
    _bits,matrix,margins,groups,_base,energy = real_partial_table(p,left,right,point)
    selected = tuple(int(group[np.argmin(energy[group])]) for group in groups)
    covered = tuple(word for word in selected if abs(energy[word]) <= 1e-7)
    if not 0 < len(covered) < len(groups):
        raise ValueError('a nonempty proper partial chart is required')
    started = time.monotonic()
    deadline = started+args.max_seconds
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=auxiliary,
        initial_covered_semantics=len(covered))
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,status='running',
        scope='norm polish and integer recovery of a partial chart, not a completed leaf',
        exhaustive=False,records=[record],certificates=[])
    active = set(covered)
    active.update(map(int,np.linspace(0,len(matrix)-1,min(2048,len(matrix)))))
    values = np.asarray(point['continuous_coefficients'],dtype=float)
    with gp.Model('partial_square_chart_maxnorm') as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = args.threads
        model.Params.Method = 1
        model.Params.SoftMemLimit = 3
        model.Params.FeasibilityTol = 1e-9
        q = model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
        maximum = model.addVar(lb=0)
        model.addConstr(q <= maximum)
        model.addConstr(q >= -maximum)
        model.addMConstr(matrix[list(covered)].astype(float),q,gp.GRB.EQUAL,np.zeros(len(covered)))
        rows = sorted(active)
        model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
        model.setObjective(maximum,gp.GRB.MINIMIZE)
        diagnostic = separated_lp(model,q,matrix,margins,active,min(deadline,started+args.lp_seconds))
        record['norm_polish'] = diagnostic
        if diagnostic['full_cube_feasible']:
            values = np.asarray(q.X)
        record['continuous_maximum'] = float(np.max(np.abs(values)))
        if record['continuous_maximum'] > 10**6:
            raise ValueError('partial point exceeds the finite integer recovery lane')
        exact = []
        for candidate in common_denominator_candidates(values,matrix[list(covered)],
                denominator_limit=1024,maximum=10000):
            try:
                recovered = partial_integer_point(matrix,margins,groups,candidate,auxiliary)
            except ValueError:
                continue
            if recovered['approximately_zero_fibers'] >= len(covered):
                exact.append(recovered)
                break
            if time.monotonic() >= deadline:
                break
        for scale,radius in ((1,1),(1.5,1),(2,1),(2,2),(3,1)):
            if time.monotonic() >= deadline or args.integer_seconds <= 0:
                break
            cap = min(10000,int(np.ceil(scale*np.max(np.abs(values))))+radius)
            if exact:
                cap = min(cap,max(map(abs,exact[0]['continuous_coefficients']))-1)
            try:
                coefficients,status,rows = integer_chart(matrix,margins,covered,scale*values,cap,
                    min(args.integer_seconds,deadline-time.monotonic()),args.threads,active,
                    coefficient_radius=radius)
            except ValueError:
                continue
            active.update(rows)
            record.setdefault('integer_neighborhoods',[]).append(dict(scale=scale,radius=radius,cap=cap,status=status))
            if coefficients is not None:
                exact.append(partial_integer_point(matrix,margins,groups,coefficients,auxiliary))
                break
        if exact:
            recovered = min(exact,key=lambda item:(-item['approximately_zero_fibers'],
                max(map(abs,item['continuous_coefficients']))))
            recovered['original_variables'] = len(left)+len(right)
            record['best_lift_point'] = recovered
            record['integer_maximum'] = max(map(abs,recovered['continuous_coefficients']))
            if recovered['approximately_zero_fibers'] == len(groups):
                certificate = verified_candidate(p,left,right,recovered['continuous_coefficients'],auxiliary,
                    'partial-chart norm recovery unexpectedly completes every square fiber')
                if certificate:
                    report['certificates'].append(certificate)
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
