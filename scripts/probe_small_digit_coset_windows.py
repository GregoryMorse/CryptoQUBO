"""Exact small-window exposure filter and feasibility-first cell resynthesis.

For a fixed integer polynomial E and decoder, a correction depending on a
window s must satisfy D(s)>=max(rhs-E) over EVERY raw assignment projecting
to s. This gives a rigorous possible-zero coverage bound even for arbitrary
nonquadratic window functions. It is not a global QUBO lower bound. Optional
local LPs use quadratic corrections and retain the old exact zero section.
"""
from __future__ import annotations
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics


def window_exposure(words,energy,valid,units,axes):
    words=np.asarray(words,dtype=np.uint64);energy=np.asarray(energy,dtype=np.int64)
    valid=np.asarray(valid,dtype=bool);units=np.asarray(units,dtype=np.int64)
    if not 1<=len(axes)<=6 or len(set(axes))!=len(axes) or any(type(a) is not int or a<0 or a>=15 for a in axes):
        raise ValueError('one to six distinct bounded window axes required')
    if not (words.shape==energy.shape==valid.shape==units.shape):raise ValueError('aligned exact raw arrays required')
    slack=energy-(~valid).astype(np.int64)
    if np.any(slack<0):raise ValueError('integer seed violates raw gap or positivity')
    labels=sum((((words>>np.uint64(axis))&1).astype(np.int64)<<j) for j,axis in enumerate(axes))
    count=1<<len(axes);minimum=np.full(count,np.iinfo(np.int64).max,dtype=np.int64)
    np.minimum.at(minimum,labels,slack)
    if np.any(minimum==np.iinfo(np.int64).max):raise ValueError('all Boolean window assignments must be represented')
    lower=-minimum;eligible=valid & (energy+lower[labels]==0)
    old_patterns=np.unique(labels[energy==0])
    if np.any(lower[old_patterns]!=0):raise AssertionError('old zero pattern has an inconsistent lower bound')
    possible=np.unique(units[eligible]);current=np.unique(units[energy==0])
    return dict(axes=tuple(axes),lower_bounds=lower,old_zero_patterns=old_patterns,
        potential_unit_coverage=len(possible),current_unit_coverage=len(current),
        eligible_units_by_pattern=[np.unique(units[eligible & (labels==s)]) for s in range(count)],
        arbitrary_window_function_upper_bound=True,global_infeasibility_proved=False)


def local_correction_lp(seed,words,phi,energy,valid,units,exposure,env,*,seconds=2):
    import gurobipy as gp
    axes=exposure['axes'];k=len(axes);local=features(np.arange(1<<k,dtype=np.uint64),k)[1].astype(np.int64)
    lower=exposure['lower_bounds'];old=exposure['old_zero_patterns']
    weights=np.asarray([len(u) for u in exposure['eligible_units_by_pattern']],dtype=np.int64)
    with gp.Model('exact_projected_relation_cell',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=seconds
        q=model.addMVar(local.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(local.astype(float),q,gp.GRB.GREATER_EQUAL,lower.astype(float))
        if len(old):model.addMConstr(local[old].astype(float),q,gp.GRB.EQUAL,np.zeros(len(old)))
        model.setObjective((weights @ local).astype(float) @ q,gp.GRB.MINIMIZE);model.optimize()
        item=dict(axes=axes,numeric_status=int(model.Status),potential_unit_coverage=exposure['potential_unit_coverage'])
        if model.Status!=gp.GRB.OPTIMAL or not model.SolCount:return item,None
        correction=np.asarray(q.X)
    local_energy=local @ correction
    if (not np.all(np.isfinite(correction)) or np.any(local_energy<lower-1e-7) or
        np.max(np.abs(local_energy[old]),initial=0)>1e-7):raise ValueError('local point violates exact projected bounds')
    n=seed['decoder']['variables'];basis=np.eye(local.shape[1],dtype=np.int64)
    aliases=tuple((axis,0,1) for axis in axes)
    embedding=np.asarray([restrict_coefficients(tuple(map(int,row)),aliases,n) for row in basis],dtype=float)
    values=np.asarray(seed['coefficients'],dtype=float)+correction @ embedding
    energies=phi.astype(float) @ values;rhs=(~valid).astype(np.int8)
    if np.any(energies<rhs-1e-7):raise ValueError('projected correction failed complete raw numeric audit')
    zero=np.flatnonzero(np.abs(energies)<1e-7)
    item['numeric_unit_coverage']=len(np.unique(units[zero]));item['old_zero_section_preserved']=True
    best=None
    for integer in common_denominator_candidates(values,phi[zero],maximum=100000,denominator_limit=256):
        if sum(abs(int(c)) for c in integer)>=2**55:continue
        checked=phi.astype(np.int64) @ np.asarray(integer,dtype=np.int64)
        if np.any(checked<rhs):continue
        covered=len(np.unique(units[checked==0]));item['integer_unit_coverage']=covered
        leaf=dict(seed['decoder'],coefficients=tuple(map(int,integer)),construction='exact_small_window_coset_resynthesis',
            resynthesis_window=axes,old_zero_section_preserved=True,uniform_linear_recurrence_proved=False)
        leaf['metrics']=metrics(leaf)
        if covered==(leaf['modulus']//2):
            leaf['verification']=verify_shared_leaf(leaf);best=leaf
        else:item['exact_incomplete_seed']=dict(decoder={key:value for key,value in leaf.items() if key not in ('coefficients','metrics')},
            coefficients=leaf['coefficients'],unit_coverage=covered,not_a_catalog_entry=True)
        break
    return item,best


def run(seed,output,*,low_modulus=16,maximum_axes=6,maximum_lps=12,seconds=60):
    import gurobipy as gp
    if (not 1<=seconds<=90 or not 0<=maximum_lps<=64 or maximum_axes not in (3,4,5,6) or
        low_modulus not in (8,16,32)):
        raise ValueError('finite small-window portfolio required')
    started=time.monotonic();decoder=seed['decoder'];n=decoder['variables']
    if n!=14 or decoder['modulus']!=1024 or not seed['integer_seed_recovered']:
        raise ValueError('verified current fourteen-coordinate incomplete seed required')
    words=np.arange(1<<n,dtype=np.uint64);bits,phi=features(words,n)
    coefficient=np.asarray(seed['coefficients'],dtype=np.int64)
    if sum(abs(int(c)) for c in coefficient)>=2**55:raise ValueError('safe exact integer seed norm required')
    energy=phi.astype(np.int64) @ coefficient
    x=decoder['left_offset']+bits.astype(np.int64) @ np.asarray(decoder['left_weights'],dtype=np.int64)
    y=decoder['right_offset']+bits.astype(np.int64) @ np.asarray(decoder['right_weights'],dtype=np.int64)
    valid=x*y%1024==1;units=y%1024
    mandatory=tuple(i for i,w in enumerate(decoder['right_weights']) if w%low_modulus)
    if not mandatory or len(mandatory)>maximum_axes:raise ValueError('low-bit signature is not a small coordinate window')
    other=tuple(i for i in range(n) if i not in mandatory);inventory=[]
    for extra in range(maximum_axes-len(mandatory)+1):
        for added in combinations(other,extra):
            axes=tuple(sorted(mandatory+added));inventory.append(window_exposure(words,energy,valid,units,axes))
    histogram=Counter(int(r['potential_unit_coverage']) for r in inventory)
    ranked=sorted(inventory,key=lambda r:(-r['potential_unit_coverage'],len(r['axes']),r['axes']))
    attempts=[];best=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for exposure in ranked:
            if (exposure['potential_unit_coverage']<=exposure['current_unit_coverage'] or len(attempts)>=maximum_lps or
                time.monotonic()-started>=seconds):break
            item,best=local_correction_lp(seed,words,phi,energy,valid,units,exposure,env,
                seconds=min(2,max(.001,seconds-(time.monotonic()-started))))
            attempts.append(item)
            if best:break
    summary=[dict(axes=r['axes'],potential_unit_coverage=r['potential_unit_coverage'],
        current_unit_coverage=r['current_unit_coverage'],lower_bounds=r['lower_bounds'].tolist(),
        old_zero_patterns=r['old_zero_patterns'].tolist()) for r in inventory]
    report=dict(format='cryptoqubo.exact-small-coset-window-resynthesis.v1',
        status='verified_finite_lift' if best else 'no_verified_complete_leaf',physical_variables=n,
        mandatory_low_bit_axes=mandatory,low_modulus=low_modulus,total_windows=len(inventory),
        arbitrary_window_coverage_bound_histogram=dict(histogram),windows=summary,attempts=attempts,
        complete_decoder_and_integer_seed_reaudited=True,old_zero_section_preserved=True,
        maximum_window_axes=maximum_axes,no_physical_variables_added=True,coefficient_envelope=None,
        global_infeasibility_proved=False,uniform_linear_recurrence_proved=False,public_catalog_mutated=False,
        seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print(dict(status=report['status'],windows=len(inventory),potential_coverage_histogram=dict(histogram),LPs=len(attempts),
        integer_coverages=[r.get('integer_unit_coverage') for r in attempts],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--closeout',type=Path,required=True);parser.add_argument('--parent',choices=('standard','class_07'),default='standard')
    parser.add_argument('--maximum-lps',type=int,default=12);parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    seed=next(s for s in json.loads(args.closeout.read_text())['incomplete_integer_seeds'] if s['parent']==args.parent)
    run(seed,args.output,low_modulus=16 if args.parent=='standard' else 32,maximum_lps=args.maximum_lps,seconds=args.seconds)
