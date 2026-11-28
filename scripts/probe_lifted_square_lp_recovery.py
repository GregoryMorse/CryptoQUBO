#!/usr/bin/env python3
"""Minimize a complete real square chart before small integer recovery.

A zero objective in energy descent can expose an unnecessarily huge real
coefficient vertex. Keep its selected witnesses, minimize its continuous
max-norm with global row separation, then independently verify every integer
recovery. A real feasible chart alone is never a catalog certificate.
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
from scripts.probe_partial_square_affine_lift import verified_candidate
from scripts.probe_square_chart_exchanges import separated_lp,integer_chart
from scripts.search_lifted_square_energy_descent import state_table


def audit_complete_real_chart(matrix,margins,groups,point):
    values = np.asarray(point['continuous_coefficients'],dtype=float)
    raw = point['selected_words']
    if (values.shape != (matrix.shape[1],) or not np.all(np.isfinite(values)) or
        len(raw) != len(groups) or any(int(word) != word for word in raw)):
        raise ValueError('a finite complete real coefficient vector and chart are required')
    selected = tuple(map(int,raw))
    if any(word not in group for word,group in zip(selected,groups)):
        raise ValueError('selected witnesses must belong to their semantic fibers')
    energy = matrix @ values
    if (np.max(margins-energy) > 1e-7 or
        np.max(np.abs(energy[list(selected)])) > 1e-6 or
        any(abs(energy[group].min()) > 1e-6 for group in groups)):
        raise ValueError('real chart failed complete-cube and zero-witness revalidation')
    return values,selected,energy


def main():
    import gurobipy as gp
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--max-seconds',type=float,default=100)
    parser.add_argument('--lp-seconds',type=float,default=40)
    parser.add_argument('--integer-seconds',type=float,default=12)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if (min(args.max_seconds,args.lp_seconds,args.threads) <= 0 or args.integer_seconds < 0
        or not np.all(np.isfinite([args.max_seconds,args.lp_seconds,args.integer_seconds]))):
        parser.error('finite positive budgets required')
    payload = json.loads(args.input.read_text())
    rows = [(row,row.get('best_lift_point') or row.get('best_point')) for row in payload['records']]
    rows = [(row,point) for row,point in rows if point]
    if not rows:
        raise ValueError('source contains no complete real point')
    row,point = min(rows,key=lambda pair:-pair[1]['approximately_zero_fibers'])
    p,left,right = payload['modulus'],row['input_basis'],row['output_basis']
    auxiliary = int(point.get('auxiliary_bits',0))
    _bits,matrix,margins,groups = state_table(p,left,right,auxiliary)
    values,selected,energy = audit_complete_real_chart(matrix,margins,groups,point)
    started = time.monotonic()
    deadline = started+args.max_seconds
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,status='running',
        exhaustive=False,scope='one complete real chart; continuous norm polish then bounded integer neighborhoods',
        initial_continuous_maximum=float(np.max(np.abs(values))),records=[],certificates=[])
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=auxiliary)
    report['records'].append(record)
    atomic_json(args.output,report)
    active = set(selected)
    active.update(map(int,np.flatnonzero(np.abs(energy) <= 1e-7)))
    invalid = np.flatnonzero(margins == 1)
    active.update(map(int,invalid[np.argsort(energy[invalid])[:128]]))
    active.update(map(int,np.linspace(0,len(matrix)-1,min(2048,len(matrix)))))
    with gp.Model('complete_real_square_chart_maxnorm') as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = args.threads
        model.Params.Method = 1
        model.Params.LPWarmStart = 2
        model.Params.SoftMemLimit = 3
        model.Params.FeasibilityTol = 1e-9
        bound = max(10000,2*float(np.max(np.abs(values))))
        if bound > 10**6:
            raise ValueError('source exceeds this small finite coefficient-recovery lane')
        q = model.addMVar(matrix.shape[1],lb=-bound,ub=bound)
        maximum = model.addVar(lb=0,ub=bound)
        model.addConstr(q <= maximum)
        model.addConstr(q >= -maximum)
        model.addMConstr(matrix[list(selected)].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
        rows = sorted(active)
        model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
        model.setObjective(maximum,gp.GRB.MINIMIZE)
        separation = separated_lp(model,q,matrix,margins,active,min(deadline,started+args.lp_seconds))
        record['norm_polish'] = separation
        if separation['full_cube_feasible']:
            candidate_values = np.asarray(q.X)
            if np.max(np.abs(matrix[list(selected)] @ candidate_values)) <= 1e-6:
                values = candidate_values
        energy = matrix @ values
        record['best_lift_point'] = dict(original_variables=len(left)+len(right),auxiliary_bits=auxiliary,
            continuous_coefficients=values.tolist(),selected_words=selected,
            fiber_minima=[float(energy[group].min()) for group in groups],
            approximately_zero_fibers=p,full_cube_separated=True)
        record['continuous_maximum'] = float(np.max(np.abs(values)))
        atomic_json(args.output,report)
        for candidate in common_denominator_candidates(values,matrix[list(selected)],
                denominator_limit=1024,maximum=10000):
            certificate = verified_candidate(p,left,right,candidate,auxiliary,
                'complete real square chart, LP norm minimization and exact denominator recovery')
            if certificate:
                report['certificates'].append(certificate)
                break
            if time.monotonic() >= deadline:
                break
        for scale,radius in ((1,1),(1.5,1),(1.5,2),(2,1),(2,2),(3,1),(4,1)):
            if args.integer_seconds <= 0 or time.monotonic() >= deadline:
                break
            cap = min(10000,int(np.ceil(scale*np.max(np.abs(values))))+radius)
            previous_cap = min((c['max_abs_coefficient'] for c in report['certificates']),default=10001)
            cap = min(cap,previous_cap-1)
            try:
                coefficients,status,integer_rows = integer_chart(matrix,margins,selected,scale*values,
                    cap,min(args.integer_seconds,deadline-time.monotonic()),args.threads,
                    active,coefficient_radius=radius)
            except ValueError:
                continue
            active.update(integer_rows)
            record.setdefault('integer_neighborhoods',[]).append(dict(scale=scale,radius=radius,cap=cap,status=status))
            if coefficients is not None:
                certificate = verified_candidate(p,left,right,coefficients,auxiliary,
                    'complete real square chart with LP-centered small integer recovery')
                if certificate:
                    report['certificates'].append(certificate)
                    atomic_json(args.output,report)
                    break
            atomic_json(args.output,report)
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
