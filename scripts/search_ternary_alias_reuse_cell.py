#!/usr/bin/env python3
"""Existential balanced-trit aliases, reused majority ports, one new port.

Each semantic (a,t,u), t=b+c-1,u=d+e-1, requires ONE zero representative.
Raw aliases need not all be zero or all admit a Boolean decoder residual.
All wrong decoder/majority assignments still have positive energy. This is
the leaf's ANY semantics, not the stronger arbitrary-input circuit contract.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def coordinate_candidates(known_count=1):
    if known_count not in (0,1,2):raise ValueError('only0/1/2 existing majority ports supported')
    raw=((np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1);a,b,c,d,e=raw.T
    known=np.column_stack((a+b+c>=2,a+d+e>=2))[:,:known_count].astype(np.int64)
    target=(1-2*a)*(b+c-1)*(d+e-1)%3
    groups=defaultdict(list)
    for i,(aa,bb,cc,dd,ee) in enumerate(raw):groups[int(aa),int(bb+cc-1),int(dd+ee-1)].append(i)
    features=np.column_stack((np.ones(32,dtype=np.int64),raw,known))
    quotient=np.arange(3**features.shape[1],dtype=np.int64)
    labels=np.zeros((len(quotient),features.shape[1]),dtype=np.int64)
    for j in range(features.shape[1]):labels[:,j]=quotient%3;quotient=quotient//3
    residual=(target[None,:]-labels@features.T)%3
    good=np.ones(len(labels),dtype=bool)
    for indices in groups.values():good&=np.any(residual[:,indices]<2,axis=1)
    if known_count==2:good&=labels[:,-1]!=0 # actual81 right radix port, not a hidden aux
    candidates=[tuple(map(int,row)) for row in labels[good]]
    # Algebraically motivated seed: a three-majority chart covers all trit
    # semantics if invalid zero aliases can be excluded without extra ports.
    preferred=(1,1,0,2,0,2,2,2)
    candidates.sort(key=lambda row:(row!=preferred,-sum(row[6:]),sum(v!=0 for v in row),row))
    return candidates,dict(total_field_labels=len(labels),semantic_trit_groups=len(groups),
        group_feasible_decoders=len(candidates),coordinate_enumeration_complete=True)


def relation_table(known_count,decoder):
    n=6+known_count;words=np.arange(1<<n,dtype=np.int64)
    bits=((words[:,None]>>np.arange(n))&1);a,b,c,d,e=bits[:,:5].T
    known=np.column_stack((a+b+c>=2,a+d+e>=2))[:,:known_count].astype(np.int64)
    correct_known=np.all(bits[:,5:5+known_count]==known,axis=1)
    features=np.column_stack((np.ones(len(words),dtype=np.int64),bits[:,:5],known))
    target=(1-2*a)*(b+c-1)*(d+e-1)%3
    valid=correct_known & ((features@np.asarray(decoder,dtype=np.int64)+bits[:,-1]-target)%3==0)
    groups=defaultdict(list)
    for word in np.flatnonzero(valid):groups[int(a[word]),int(b[word]+c[word]-1),int(d[word]+e[word]-1)].append(int(word))
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(words),dtype=np.int64)))
    if len(groups)!=18:raise ValueError('decoder omits a balanced-trit semantic group')
    return matrix,valid,[group for _,group in sorted(groups.items())]


def verify_alias_cell(q,known_count,decoder):
    matrix,valid,groups=relation_table(known_count,decoder)
    if len(q)!=matrix.shape[1] or any(type(v) is not int for v in q):return None
    if max(map(abs,q))>10**7:raise ValueError('integer audit guard exceeded')
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[group])!=0 for group in groups):return None
    return dict(coefficients=q,decoder_coefficients=decoder,existing_majority_ports=known_count,new_exposed_ports=1,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        verification=dict(independent_entire_integer_cube=True,assignments=len(valid),semantic_trit_groups=18,
            raw_zero_words=np.flatnonzero(energy==0).tolist(),minimum_invalid_energy=int(energy[~valid].min()),
            any_input_alias_semantics=True))


def recover(values,matrix,valid,groups,known_count,decoder):
    energy=matrix@values
    if np.any(energy<np.where(valid,0.,1.)-1e-6) or any(abs(float(energy[group].min()))>1e-6 for group in groups):return None
    selected=[int(group[np.argmin(energy[group])]) for group in groups]
    for coefficients in common_denominator_candidates(values,matrix[selected],denominator_limit=1024,maximum=10**6):
        certificate=verify_alias_cell(tuple(map(int,coefficients)),known_count,decoder)
        if certificate is not None:return certificate
    return None


def search(known_count=1,seconds=45):
    import gurobipy as gp
    started=time.monotonic();candidates,enumeration=coordinate_candidates(known_count)
    report=dict(format='cryptoqubo.ternary-alias-reuse-cell.v1',known_count=known_count,status='unknown',
        scope='18 balanced-trit input semantics, ANY raw aliases, specified existing majority outputs and one new radix port',
        enumeration=enumeration,certificates=[],trials=[],uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for decoder in candidates:
            if time.monotonic()-started>seconds-2:break
            matrix,valid,groups=relation_table(known_count,decoder)
            with gp.Model('trit_alias_all_valid_lp_sufficient_only',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.5
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize()
                trial=dict(decoder=decoder,valid_aliases=int(valid.sum()),all_alias_zero_lp_status=int(model.Status))
                certificate=recover(q.X,matrix,valid,groups,known_count,decoder) if model.SolCount else None
            if certificate is None and time.monotonic()-started<seconds-2:
                with gp.Model('trit_alias_any_representative_feasibility',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.TimeLimit=min(2,seconds-(time.monotonic()-started)-1)
                    model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                    model.Params.IntegralityFocus=1;model.Params.NumericFocus=2
                    q=model.addMVar(matrix.shape[1],lb=-1000,ub=1000)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    for i,group in enumerate(groups):
                        selector=model.addVars(len(group),vtype=gp.GRB.BINARY,name=f'w{i}')
                        model.addConstr(gp.quicksum(selector.values())==1)
                        for j,word in enumerate(group):model.addGenConstrIndicator(selector[j],True,matrix[word].astype(float)@q==0)
                    model.setObjective(0);model.optimize();trial['joint_status']=int(model.Status)
                    if model.SolCount:certificate=recover(q.X,matrix,valid,groups,known_count,decoder)
            report['trials'].append(trial)
            if certificate is not None:
                report.update(status='sat',certificates=[certificate],seconds=time.monotonic()-started)
                return report
    report['seconds']=time.monotonic()-started
    if not candidates:report['status']='exact_no_group_feasible_decoder_in_specified_span'
    elif len(report['trials'])==len(candidates):report['status']='all_finite_decoder_lanes_finished_without_verified_cell'
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--known-count',type=int,choices=(0,1,2),default=1)
    parser.add_argument('--seconds',type=float,default=45);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=search(args.known_count,args.seconds)
    atomic_json(args.output,result);print({k:result[k] for k in ('known_count','status','seconds')})
