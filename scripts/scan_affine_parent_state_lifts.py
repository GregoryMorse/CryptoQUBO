#!/usr/bin/env python3
"""Finite seeded high-bit radix lifts: unbounded LP before coefficient polish.

Preserve ALL zeros of an independently verified parent, lift each residual
weight by either zero or the old period, and append one half-weight state.
The new state is determined arithmetically, not selected by a MILP. Complete
scans exclude only this parent-chart grammar, never all radix pairs.
"""
from __future__ import annotations
import argparse
from collections import Counter
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_aggregate_inverse_radix import residual_radix_case,known_small_source,embed
from scripts.search_free_parent_semantic_cell import energy_grid,exact_audit,LazyCone,recover
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import LEFT
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def parent_seed(r):
    if r not in range(7,12):raise ValueError('verified majority seeds limited to r7to11')
    weights=tuple(w%(1<<r)//64 for w in LEFT[11:20] if w%(1<<r))
    case=residual_radix_case(r,weights)
    q=known_small_source(case)
    if q is None:raise AssertionError('missing independently audited parent source')
    audit=exact_audit(case,q)
    return case,q,audit


def lift_frame(parent,q,audit):
    p,k=parent['p'],parent['s'];n=p+k+2
    aliases=tuple((i if i<p else i+1,0,1) for i in range(p+k))
    domain=restrict_coefficients(q,aliases,n)
    old=np.asarray(audit['zero_words'],dtype=np.uint64)
    raw=(old&((1<<p)-1)).astype(np.int64);codes=(old>>p).astype(np.int64)
    raw=np.repeat(raw,2)+np.tile(np.asarray((0,1<<p)),len(old))
    codes=np.repeat(codes,2)
    if set(map(int,raw))!=set(range(1<<(p+1))):raise AssertionError('parent zeros omit child prefixes')
    base=raw.astype(np.uint64)+(codes.astype(np.uint64)<<(p+1))
    words=np.repeat(base,2)+np.tile(np.asarray((0,1<<(n-1)),dtype=np.uint64),len(base))
    _,matrix=features(words,n)
    if matrix.size*8>16*(1<<20):raise ValueError('conditional feature matrix exceeds 16MiB')
    # Every domain-zero word participates, not only one preferred parent zero.
    return dict(n=n,p=p+1,s=k+1,raw=raw,codes=codes,words=words,
                matrix=matrix.astype(float),domain_coefficients=domain,
                candidate_count=1<<k)


def lifted_geometry(parent,frame,mask):
    k=parent['s'];period=1<<(parent['r']-6)
    if not 0<=mask<1<<k:raise ValueError('lift mask outside the finite parent alphabet')
    weights=tuple(w+period*((mask>>i)&1) for i,w in enumerate(parent['radix_units']))+(period,)
    case=residual_radix_case(parent['r']+1,weights)
    state_bits=parent['state_bits'][frame['codes']]
    difference=(case['labels'][frame['raw']]-state_bits@np.asarray(weights[:-1]))%(2*period)
    if not np.all((difference==0)|(difference==period)):
        raise AssertionError('old inverse chart did not lift to one Boolean high carry')
    carry=difference//period
    correct=np.repeat(carry,2)==np.tile((0,1),len(carry))
    selected=frame['words'][correct]
    initial=case['initial'].copy()
    for word in selected:
        raw=int(word)&((1<<case['p'])-1);code=int(word)>>case['p']
        if not case['valid'][raw,code]:raise AssertionError('lifted zero decodes incorrectly')
        initial[raw]=code
    domain=np.asarray(frame['domain_coefficients'],dtype=np.int64)
    values=energy_grid(case,domain)
    if np.any(values<0) or int((values==0).sum())!=len(frame['words']):
        raise AssertionError('functional rows do not exhaust the parent-zero domain')
    case.update(initial=initial,domain_coefficients=tuple(map(int,domain)),domain_energy=values,
                active_domain=values==0,soft_memory_gib=1.5,lp_time_slice=1,
                no_old_parent_meanings_prescribed=False,seeded_parent_chart=True)
    return case,correct


def run(output,parent_r=9,seconds=120,lp_seconds=2,polish_seconds=10):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    parent,q,audit=parent_seed(parent_r);frame=lift_frame(parent,q,audit)
    report=dict(format='cryptoqubo.seeded-parent-radix-lifts.v1',status='running',
        parent_r=parent_r,child_r=parent_r+1,modulus=1<<(parent_r+1),
        candidate_count=frame['candidate_count'],tested=0,trace=[],
        LPs=0,full_cube_oracles=0,separated_rows=0,certificates=[],
        parent_zero_words=len(audit['zero_words']),
        target_legacy_variables=2*parent_r+parent['s']+3,
        no_old_parent_meanings_prescribed=False,all_parent_zeros_preserved_in_feasibility=True,
        public_catalog_mutated=False,uniform_linear_family_proved=False,
        numerical_infeasibility_not_exact_UNSAT=True)
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_parent_one_high_state',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.5
            model.Params.FeasibilityTol=1e-9
            variables=model.addMVar(frame['matrix'].shape[1],lb=-gp.GRB.INFINITY)
            lower=model.addMConstr(frame['matrix'],variables,gp.GRB.GREATER_EQUAL,np.zeros(len(frame['words'])))
            upper=model.addMConstr(frame['matrix'],variables,gp.GRB.LESS_EQUAL,np.full(len(frame['words']),gp.GRB.INFINITY))
            model.setObjective(0)
            for mask in range(frame['candidate_count']):
                if time.monotonic()>=deadline:break
                begin=time.monotonic();case,correct=lifted_geometry(parent,frame,mask)
                lower.RHS=(~correct).astype(float)
                upper.RHS=np.where(correct,0.,gp.GRB.INFINITY)
                model.Params.TimeLimit=max(.01,min(lp_seconds,deadline-time.monotonic()))
                model.optimize();report['LPs']+=1
                row=dict(mask=mask,radix_units=case['radix_units'],numeric_status=int(model.Status),
                    solutions=int(model.SolCount),seconds=time.monotonic()-begin)
                report['trace'].append(row);report['tested']+=1
                if model.SolCount:
                    values=variables.X.copy();row['continuous_feasible']=True
                    known=known_small_source(case)
                    if known is not None:case['known_coefficients']=known
                    cone=LazyCone(case,env,report);cone.add(frame['words'])
                    try:point=recover(case,cone,case['initial'],values,
                                      min(deadline,time.monotonic()+polish_seconds))
                    finally:cone.model.dispose()
                    if point is not None:
                        integer,child_audit=point
                        child_audit.update(all_old_parent_meanings_released=False,
                            parent_chart_seeded_in_feasibility=True)
                        leaf=embed(case,integer,child_audit)
                        leaf.update(no_old_parent_meanings_prescribed=False,
                                    construction_type='seeded_parent_one_high_state_lift',
                                    parent_r=parent_r,parent_lift_mask=mask)
                        report['certificates'].append(leaf)
                        row.update(status='verified_sat',metrics=leaf['metrics'])
                    else:row['status']='integer_recovery_unknown'
                else:row['status']='numeric_infeasible_fixed_parent_lift' if model.Status==gp.GRB.INFEASIBLE else 'unknown'
                if mask%8==0 or row['status']=='verified_sat':atomic_json(output,report)
    report.update(status='complete' if report['tested']==frame['candidate_count'] else 'partial',
        seconds=time.monotonic()-started,scope='ALL one-half-state high-bit weight lifts of this verified parent zero chart only',
        outcomes=dict(Counter(row['status'] for row in report['trace'])))
    atomic_json(output,report)
    print(dict(status=report['status'],parent_r=parent_r,tested=report['tested'],
               outcomes=report['outcomes'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--parent-r',type=int,default=9)
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--lp-seconds',type=float,default=2)
    p.add_argument('--polish-seconds',type=float,default=10);a=p.parse_args()
    run(a.output,a.parent_r,a.seconds,a.lp_seconds,a.polish_seconds)
