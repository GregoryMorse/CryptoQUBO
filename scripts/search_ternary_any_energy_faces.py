#!/usr/bin/env python3
"""Coefficient-first ANY-alias search by bounded concave-energy descent.

For a fixed decoder, require E>=0 on valid words and E>=1 on invalid words.
The constant-one polynomial is always feasible. Minimize the sum over
semantic groups of min(alias energies), alternating a cheapest-alias choice
and an unbounded coefficient LP. A zero objective gives actual ANY coverage.
Nonzero local minima/timeouts NEVER imply infeasibility. No Boolean master
or coefficient box is needed. Real points still require exact integer audit.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def cheapest_aliases(energies,groups,rng):
    energies=np.asarray(energies,dtype=np.float64)
    selected=[]
    for group in groups:
        if not group:
            raise ValueError('semantic group without a valid alias')
        values=energies[group];minimum=float(values.min())
        tied=np.flatnonzero(values<=minimum+1e-9)
        selected.append(int(group[int(rng.choice(tied))]))
    return selected


def architecture(name):
    if name=='243':
        from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_DECODER
        from scripts.search_ternary_merged_weighted_cell import decoder_table,verify_and_extend
        seed=tuple(TERNARY243_MERGED_CORRECTION_DECODER[:11])
        return seed,lambda labels:decoder_table(labels,(3,3)),lambda q,labels:verify_and_extend(q,labels,(3,3)),9,3,23
    if name=='729-frozen':
        from scripts.search_ternary729_joint_lift_cell import decoder_table,verify_and_extend
        return (0,)*15,lambda labels:decoder_table(labels,2),lambda q,labels:verify_and_extend(q,labels,2),3,1,29
    if name=='729-released':
        from scripts.search_ternary729_released_precision_cell import BASE_LABELS,decoder_table,verify_and_extend
        return BASE_LABELS,decoder_table,verify_and_extend,27,9,29
    raise ValueError('unsupported bounded cell architecture')


def search(name,seconds=40,random_seed=0,max_charts=32,restarts=1,release_middle=False,technology=None):
    import gurobipy as gp
    if not 0<seconds<=90 or not 1<=max_charts<=128 or not 1<=restarts<=8:
        raise ValueError('finite single-thread face probe required')
    seed,decode,audit,modulus,step,variables=architecture(name) if technology is None else technology
    if release_middle:
        if name!='729-released':
            raise ValueError('middle precision freedom belongs only to the released729 architecture')
        step=3
    rng=np.random.default_rng(random_seed);began=time.monotonic()
    report=dict(format='cryptoqubo.ternary-any-energy-faces.v1',status='unknown',
        architecture=name,seed=random_seed,candidate_affine_variables=variables,
        scope='Alternating cheapest semantic alias and unbounded quadratic coefficient LP; local minima are not UNSAT',
        coefficient_LP_has_no_artificial_box=True,Boolean_master_used=False,
        middle_precision_labels_released=release_middle,restarts_per_chart=restarts,charts=[],certificates=[],uniform_linear_recurrence_proved=False,
        global_infeasibility_proved=False,best_covered_groups=0)
    seen=set()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for chart in range(max_charts):
            if seconds-(time.monotonic()-began)<=2:
                break
            labels=tuple(seed)
            if chart:
                labels=list(seed)
                slots=rng.choice(len(labels),size=1 if chart<1+2*len(labels) else len(labels),replace=False)
                for slot in slots:
                    labels[int(slot)]=(labels[int(slot)]+step*int(rng.integers(1,modulus//step)))%modulus
                labels=tuple(labels)
            if labels in seen:
                continue
            seen.add(labels)
            _bits,matrix,valid,groups=decode(labels)
            if any(not group for group in groups):
                continue
            trial=dict(decoder_labels=labels,iterations=[],semantic_groups=len(groups))
            report['charts'].append(trial)
            with gp.Model('coefficient_first_ANY_faces',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                current=np.zeros(matrix.shape[1]);current[-1]=1
                weights=rng.integers(1,5,size=len(groups));last=None;stalls=0;restart=0
                for iteration in range(24*restarts):
                    remaining=seconds-(time.monotonic()-began)
                    if remaining<=2:
                        break
                    selected=cheapest_aliases(matrix@current,groups,rng)
                    objective=weights@matrix[selected]
                    model.setObjective(objective.astype(float)@q)
                    model.Params.TimeLimit=min(1,remaining-1);model.optimize()
                    if model.Status==gp.GRB.INFEASIBLE:
                        raise AssertionError('coefficient LP excluded feasible constant-one polynomial')
                    if not model.SolCount:
                        trial['stop_status']=int(model.Status);break
                    current=np.asarray(q.X);energies=matrix@current
                    if np.any(energies-(~valid).astype(int)<-1e-6):
                        trial['stop_reason']='numerically_invalid_LP_point';break
                    cheapest=cheapest_aliases(energies,groups,rng)
                    minimum=energies[cheapest]
                    covered=int(np.count_nonzero(np.abs(minimum)<1e-7))
                    cost=float(weights@minimum)
                    trial['iterations'].append(dict(iteration=iteration,restart=restart,LP_status=int(model.Status),
                        numerical_covered_groups=covered,weighted_ANY_energy=cost,
                        selected_rows=cheapest))
                    if covered>report['best_covered_groups']:
                        report.update(best_covered_groups=covered,best_decoder_labels=labels,
                            best_real_coefficients=current.tolist(),semantic_groups=len(groups))
                    if covered==len(groups):
                        for candidate in common_denominator_candidates(current,matrix[cheapest],denominator_limit=1024,maximum=10**6):
                            cert=audit(tuple(map(int,candidate)),labels)
                            if cert is not None:
                                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began)
                                return report
                        trial['stop_reason']='real_ANY_point_integer_recovery_pending';break
                    stalls=stalls+1 if last is not None and abs(cost-last)<1e-7 else 0
                    last=cost
                    if stalls>=3:
                        if restart<restarts-1:
                            restart+=1;current=np.zeros(matrix.shape[1]);current[-1]=1
                            weights=rng.integers(1,5,size=len(groups));last=None;stalls=0
                            continue
                        trial['stop_reason']='local_energy_plateau_not_infeasibility';break
    report.update(seconds=time.monotonic()-began,distinct_decoder_charts=len(seen))
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--architecture',choices=('243','729-frozen','729-released'),required=True)
    parser.add_argument('--seconds',type=float,default=40)
    parser.add_argument('--random-seed',type=int,default=0)
    parser.add_argument('--max-charts',type=int,default=32)
    parser.add_argument('--restarts',type=int,default=1)
    parser.add_argument('--release-middle',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=search(args.architecture,args.seconds,args.random_seed,args.max_charts,args.restarts,args.release_middle)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds','best_covered_groups')})
