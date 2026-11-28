#!/usr/bin/env python3
"""Shareable trit-code cells: fixed input aliases depend ONLY on sign and trit.

Exhaustive affine modulo-three labels precede 256-row unbounded LP tests.
Each input semantic has a unique raw code, so independent cells sharing a
trit can always compose. This is stronger than ANY input aliases; negatives
remain restricted to this alphabet. No artificial maxQ feasibility limit.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def code_valid(a,b,c,orientation):
    if orientation=='forward':return b<=c
    if orientation=='reverse':return b>=c
    if orientation=='signed_forward':return (b-c)*(1-2*a)<=0
    if orientation=='signed_reverse':return (b-c)*(1-2*a)>=0
    raise ValueError('unknown thermometer alias orientation')


def decoder_candidates(first='forward',second='forward'):
    raw=(np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1;a,b,c,d,e=raw.T
    good=code_valid(a,b,c,first)&code_valid(a,d,e,second)
    raw=raw[good];a,b,c,d,e=raw.T
    if len(raw)!=18:raise AssertionError('shareable codes must have exactly18 semantic inputs')
    known=np.column_stack((a+b+c>=2,a+d+e>=2)).astype(np.int64)
    features=np.column_stack((np.ones(18,dtype=np.int64),raw,known))
    target=(1-2*a)*(b+c-1)*(d+e-1)
    numbers=np.arange(3**8,dtype=np.int64);labels=np.column_stack([numbers//3**j%3 for j in range(8)])
    residual=(target[None,:]-labels@features.T)%3
    keep=np.all(residual<2,axis=1)
    decoders=[tuple(map(int,row))+(1,) for row in labels[keep]]
    decoders.sort(key=lambda r:(sum(v!=0 for v in r),r))
    return decoders,dict(affine_field_labels=6561,complete=True,semantic_trit_groups=18,
        first_alias_orientation=first,second_alias_orientation=second,Boolean_residual_decoders=len(decoders))


def relation_table(decoder,first,second):
    words=np.arange(256,dtype=np.int64);bits=(words[:,None]>>np.arange(8))&1
    a,b,c,d,e=bits[:,:5].T;target=(1-2*a)*(b+c-1)*(d+e-1)
    valid=code_valid(a,b,c,first)&code_valid(a,d,e,second)
    valid&=(bits[:,5]==(a+b+c>=2))&(bits[:,6]==(a+d+e>=2))
    valid&=(np.column_stack((np.ones(256,dtype=np.int64),bits))@np.asarray(decoder)-target)%3==0
    if valid.sum()!=18:raise AssertionError('selected decoder must cover exactly one raw code per trit semantic')
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(8),2)],np.ones(256,dtype=np.int64)))
    return bits,matrix,valid


def verify(q,decoder,first,second):
    if len(q)!=37 or any(type(v) is not int for v in q) or max(map(abs,q))>10**7:return None
    bits,matrix,valid=relation_table(decoder,first,second);energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy[valid]!=0) or np.any(energy[~valid]<1):return None
    return dict(status='sat',variables=8,raw_input_variables=5,existing_majority_ports=2,
        new_exposed_ports=1,hidden_auxiliaries=0,decoder_modulus=3,decoder_coefficients=decoder,
        coefficients=q,first_alias_orientation=first,second_alias_orientation=second,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        verification=dict(assignments=256,semantic_trit_groups=18,raw_zero_words=np.flatnonzero(energy==0).tolist(),
            minimum_invalid_energy=int(energy[~valid].min()),exact_integer_cube_verified=True,
            input_alias_rule_only_depends_on_sign_and_own_trit=True,shared_input_aliases_compatible=True),
        uniform_recurrence_proved=False)


def search(first='forward',second='forward',seconds=60,start=0,maximum=2048):
    import gurobipy as gp
    if not 0<seconds<=120 or not 0<=start or not 1<=maximum<=2048:raise ValueError('finite lane budget required')
    began=time.monotonic();decoders,enumeration=decoder_candidates(first,second)
    report=dict(format='cryptoqubo.shareable-trit-alias-cell.v1',status='unknown',enumeration=enumeration,
        start_lane=start,maximum_lanes=maximum,trials=[],certificates=[],
        scope='Fixed sign-local trit aliases, two reused majority states and one fresh Boolean affine mod3 port',
        maxQ_restriction_before_feasibility=False,uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for decoder in decoders[start:start+maximum]:
            if time.monotonic()-began>seconds-1:break
            bits,matrix,valid=relation_table(decoder,first,second)
            with gp.Model('shareable_product_chart_unbounded_lp',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.5
                q=model.addMVar(37,lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(18))
                model.setObjective(0);model.optimize();report['trials'].append(dict(decoder=decoder,lp_status=int(model.Status)))
                if model.SolCount:
                    for candidate in common_denominator_candidates(q.X,matrix[valid],denominator_limit=1024,maximum=10**6):
                        cert=verify(tuple(map(int,candidate)),decoder,first,second)
                        if cert is not None:
                            report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began);return report
    report['status']='complete_label_census_without_verified_cell_in_specified_code_family' if len(report['trials'])==len(decoders) and not start else 'finite_slice_without_verified_cell'
    report['seconds']=time.monotonic()-began;return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);choices=('forward','reverse','signed_forward','signed_reverse')
    p.add_argument('--first',choices=choices,default='forward');p.add_argument('--second',choices=choices,default='forward')
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--start-lane',type=int,default=0)
    p.add_argument('--maximum-lanes',type=int,default=2048);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    r=search(a.first,a.second,a.seconds,a.start_lane,a.maximum_lanes);atomic_json(a.output,r)
    print({k:r[k] for k in ('status','enumeration','seconds')})
