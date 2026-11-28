#!/usr/bin/env python3
"""Feasibility-first higher-precision ANY-trit cell with shared majority ports.

Release the old22-zero chart. Enumerate mod3 decoder labels, then exact GF3
lifts using forced singleton extreme-trit fibers before testing alias groups.
Only surviving complete18-group decoders reach a coefficient LP/MILP.
"""
from __future__ import annotations
import argparse
import itertools
from collections import defaultdict
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_centered_prime_square_labels import affine_solutions
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def decoder_candidates():
    bits=(np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1;a,b,c,d,e=bits.T
    known=np.column_stack((a+b+c>=2,a+d+e>=2)).astype(np.int64)
    raw=np.column_stack((np.ones(32,dtype=np.int64),bits,known))
    target=(1-2*a)*(b+c-1)*(d+e-1)
    semantic=defaultdict(list)
    for i in range(32):semantic[int(a[i]),int(b[i]+c[i]-1),int(d[i]+e[i]-1)].append(i)
    forced=np.asarray([ids[0] for ids in semantic.values() if len(ids)==1],dtype=np.int64)
    numbers=np.arange(3**8,dtype=np.int64);lows=np.zeros((len(numbers),8),dtype=np.int64)
    for j in range(8):lows[:,j]=numbers%3;numbers//=3
    residual=(target[None,:]-lows@raw.T)%3
    good=np.ones(len(lows),dtype=bool);without_extra=np.ones(len(lows),dtype=bool)
    for ids in semantic.values():
        good&=np.any(residual[:,ids]<2,axis=1)
        without_extra&=np.any(residual[:,ids]==0,axis=1)
    decoders=[];lift_count=0
    for low in lows[good]:
        z=(target-raw@low)%3;allowed=z<2
        matrix=np.column_stack((raw,z));rhs=(target-raw@low-z)//3
        for delta in affine_solutions(matrix[forced],rhs[forced],3,maximum_nullity=9):
            lift_count+=1;valid=allowed & ((matrix@delta-rhs)%3==0)
            if not all(np.any(valid[ids]) for ids in semantic.values()):continue
            decoder=(*map(int,low+3*delta[:8]),int(1+3*delta[8]))
            decoders.append(decoder)
    decoders=sorted(set(decoders),key=lambda row:(sum(min(v,9-v) for v in row),row))
    return decoders,dict(mod3_labels_enumerated=3**8,mod3_group_feasible=int(good.sum()),
        without_new_port_mod3_group_feasible=int(without_extra.sum()),
        forced_singleton_semantic_groups=len(forced),high_digit_lifts_tested=lift_count,
        mod9_group_feasible=len(decoders),enumeration_complete=True,
        scope='Fixed two-majority plus one Boolean-port decoder, nonzero mod3 new-port coefficient; complemented new-port gauge normalizes coefficient mod3 to1')


def relation_table(decoder):
    words=np.arange(256,dtype=np.int64);bits=(words[:,None]>>np.arange(8))&1
    a,b,c,d,e=bits[:,:5].T
    target=(1-2*a)*(b+c-1)*(d+e-1)
    valid=(bits[:,5]==(a+b+c>=2))&(bits[:,6]==(a+d+e>=2))
    valid&=(np.column_stack((np.ones(256,dtype=np.int64),bits))@np.asarray(decoder)-target)%9==0
    groups=defaultdict(list)
    for w in np.flatnonzero(valid):groups[int(a[w]),int(b[w]+c[w]-1),int(d[w]+e[w]-1)].append(int(w))
    if len(groups)!=18:raise AssertionError('algebraic decoder lost an input semantic group')
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(8),2)],np.ones(256,dtype=np.int64)))
    return matrix,valid,list(groups.values())


def verify_cell(q,decoder):
    if len(q)!=37 or any(type(v) is not int for v in q) or max(map(abs,q))>10**7:return None
    matrix,valid,groups=relation_table(decoder);energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1):return None
    if any(np.min(energy[group])!=0 for group in groups):return None
    return dict(status='sat',coefficients=q,decoder_coefficients=decoder,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),
        coefficient_l1=sum(map(abs,q)),hidden_auxiliaries=0,
        verification=dict(assignments=256,semantic_trit_groups=18,raw_zero_words=np.flatnonzero(energy==0).tolist(),
            minimum_invalid_energy=int(energy[~valid].min()),exact_integer_cube_verified=True,any_input_alias_semantics=True))


def recover(values,matrix,valid,groups,decoder):
    energy=matrix@values
    if np.any(energy<np.where(valid,0,1)-1e-6) or any(abs(energy[group].min())>1e-6 for group in groups):return None
    selected=[group[np.argmin(energy[group])] for group in groups]
    for candidate in common_denominator_candidates(values,matrix[selected],denominator_limit=1024,maximum=10**6):
        result=verify_cell(tuple(map(int,candidate)),decoder)
        if result is not None:return result
    return None


def search(seconds=60,maximum_lanes=256,start_lane=0):
    import gurobipy as gp
    if not 0<seconds<=120 or not 1<=maximum_lanes<=1024 or not 0<=start_lane<=1024:
        raise ValueError('finite single-thread lane budget required')
    started=time.monotonic();decoders,enumeration=decoder_candidates()
    report=dict(format='cryptoqubo.any-trit-mod9-cell.v1',status='unknown',enumeration=enumeration,trials=[],certificates=[],
        scope='Specified8-coordinate two-majority/one-new-port relation; ANY18 semantic groups, no maxQ restriction before feasibility',
        uniform_recurrence_proved=False,start_lane=start_lane,maximum_lanes=maximum_lanes)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for decoder in decoders[start_lane:start_lane+maximum_lanes]:
            if time.monotonic()-started>seconds-2:break
            matrix,valid,groups=relation_table(decoder)
            with gp.Model('all_valid_zero_sufficient_lp_only',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.3
                q=model.addMVar(37,lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize()
                trial=dict(decoder=decoder,valid_aliases=int(valid.sum()),all_alias_zero_lp_status=int(model.Status))
                certificate=recover(q.X,matrix,valid,groups,decoder) if model.SolCount else None
            if certificate is None and time.monotonic()-started<seconds-2:
                with gp.Model('any_alias_unbounded_Q_feasibility_box1000',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=2
                    model.Params.TimeLimit=min(1,seconds-(time.monotonic()-started)-1)
                    model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                    model.Params.NumericFocus=2;model.Params.IntegralityFocus=1
                    q=model.addMVar(37,lb=-1000,ub=1000)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    for i,group in enumerate(groups):
                        selector=model.addVars(len(group),vtype=gp.GRB.BINARY,name=f'w{i}')
                        model.addConstr(gp.quicksum(selector.values())==1)
                        for j,word in enumerate(group):model.addGenConstrIndicator(selector[j],True,matrix[word].astype(float)@q==0)
                    model.setObjective(0);model.optimize();trial['joint_status']=int(model.Status)
                    if model.SolCount:certificate=recover(q.X,matrix,valid,groups,decoder)
            report['trials'].append(trial)
            if certificate is not None:
                report.update(status='sat',certificates=[certificate]);break
    if not decoders:report['status']='exact_no_mod9_decoder_in_specified_port_family'
    elif not report['certificates'] and len(report['trials'])==len(decoders) and start_lane==0:
        report['status']='all_decoder_lanes_finished_without_verified_cell_not_a_cap_free_UNSAT'
    elif not report['certificates'] and len(report['trials'])==len(decoders[start_lane:start_lane+maximum_lanes]):
        report['status']='specified_decoder_slice_finished_without_verified_cell_not_a_cap_free_UNSAT'
    report['seconds']=time.monotonic()-started;return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--seconds',type=float,default=60)
    parser.add_argument('--maximum-lanes',type=int,default=256);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--start-lane',type=int,default=0)
    args=parser.parse_args();result=search(args.seconds,args.maximum_lanes,args.start_lane);atomic_json(args.output,result)
    print({k:result[k] for k in ('status','enumeration','seconds')})
