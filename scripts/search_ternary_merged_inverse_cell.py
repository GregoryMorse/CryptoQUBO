#!/usr/bin/env python3
"""Encode the ACTUAL weighted inverse correction, not three separate products.

W=s*(2*t*u+3*u*u+6*t*v) modulo9. The old ANY low-product cell
provides W modulo3; two exposed high-carry ports complete W jointly.
All affine high-digit labels and ANY shared input representatives are free.
Feasibility uses unbounded real quadratic coefficients, and only verified
integer full-cube formulas are SAT. Exact cross-label Farkas cuts precede
any larger/longer coefficient solve. The frozen low chart is explicit scope.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from functools import lru_cache
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY_ALIAS_REUSE_CELL,ternary_alias_reuse_zero_bits
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.search_ternary_context_product_cell import recover_conditional_farkas

# Constant FIRST; physical prefix a,b,c,d,e,f,g,Mt,Mu,Ztu.
LOW=np.asarray((2,2,0,1,0,1,0,0,1,1,2),dtype=np.int64)
EXACT_SEED=np.asarray((5,8,0,7,6,4,0,0,7,4,2),dtype=np.int64)


@lru_cache(maxsize=1)
def prefix_table():
    rows=[]
    for old in ternary_alias_reuse_zero_bits():
        a,b,c,d,e,mt,mu,z=old
        for f,g in itertools.product((0,1),repeat=2):rows.append((a,b,c,d,e,f,g,mt,mu,z))
    inputs=np.asarray(rows,dtype=np.int64);a,b,c,d,e,f,g=inputs[:,:7].T
    s=1-2*a;t=b+c-1;u=d+e-1;v=f+g-1;target=s*(2*t*u+3*u*u+6*t*v)
    features=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs))
    if np.any((target-features@LOW)%3):raise AssertionError('merged low decoder is not valid')
    rhs=(target-features@LOW)//3;groups=defaultdict(list)
    for i,row in enumerate(inputs):
        a,b,c,d,e,f,g=map(int,row[:7]);groups[a,b+c-1,d+e-1,f+g-1].append(i)
    if len(groups)!=54 or len(inputs)!=88:raise AssertionError('prefix loses shared trit semantic coverage')
    return inputs,target,features,rhs,[groups[k] for k in sorted(groups)]


def prefix_coefficients():
    n=12;linear=[0]*n;pairs={};nodes=(0,1,2,3,4,7,8,9)
    for i,v in enumerate(TERNARY_ALIAS_REUSE_CELL[:8]):linear[nodes[i]]+=v
    for (i,j),v in zip(itertools.combinations(nodes,2),TERNARY_ALIAS_REUSE_CELL[8:-1]):pairs[i,j]=v
    return tuple(_assemble_coefficients(n,0,linear,pairs,TERNARY_ALIAS_REUSE_CELL[-1]))


@lru_cache(maxsize=1)
def conditional_geometry():
    inputs,_target,_features,_rhs,groups=prefix_table();rows=[]
    for row in inputs:
        for code in range(4):rows.append((*map(int,row),code&1,code>>1))
    bits=np.asarray(rows,dtype=np.int64)
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(12),2)],np.ones(len(bits),dtype=np.int64)))
    return bits,matrix,groups


def conditional_table(delta):
    if len(delta)!=11 or any(type(v) is not int or not 0<=v<3 for v in delta):raise ValueError('eleven exact GF3 labels required')
    bits,matrix,groups=conditional_geometry();_inputs,_target,features,rhs,_groups=prefix_table()
    residual=(rhs-features@np.asarray(delta))%3
    valid=(bits[:,-2:].sum(axis=1)-np.repeat(residual,4))%3==0
    semantic_groups=[[4*i+code for i in group for code in range(4) if valid[4*i+code]] for group in groups]
    if any(not g for g in semantic_groups):raise AssertionError('two high bits must represent every trit high digit')
    return bits,matrix,valid,semantic_groups


@lru_cache(maxsize=1)
def complete_geometry():
    words=np.arange(4096,dtype=np.int64);bits=(words[:,None]>>np.arange(12))&1
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(12),2)],np.ones(len(bits),dtype=np.int64)))
    energy=matrix@np.asarray(prefix_coefficients(),dtype=np.int64)
    if np.any(energy<0) or np.count_nonzero(energy==0)!=352:raise AssertionError('entire prefix graph failed integer audit')
    return bits,matrix,energy


def verify_and_extend(q,delta):
    if len(q)!=79 or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:return None
    _bits,matrix,valid,groups=conditional_table(tuple(delta));energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[g])!=0 for g in groups):return None
    full,full_matrix,prefix_energy=complete_geometry();extra=full_matrix@np.asarray(q,dtype=np.int64)
    outside=prefix_energy>0;weight=max(1,int(((1-extra[outside]+prefix_energy[outside]-1)//prefix_energy[outside]).max()))
    assembled=tuple(map(int,np.asarray(q)+weight*np.asarray(prefix_coefficients())))
    combined=full_matrix@np.asarray(assembled,dtype=np.int64)
    if np.any(combined<0) or np.any(combined[outside]<1):raise AssertionError('merged penalty extension failed')
    decoder=tuple(map(int,LOW+3*np.asarray(delta)))+(3,3);covered=set();zeros=np.flatnonzero(combined==0)
    for w in zeros:
        row=full[w];a,b,c,d,e,f,g=map(int,row[:7]);s=1-2*a;t=b+c-1;u=d+e-1;v=f+g-1
        target=s*(2*t*u+3*u*u+6*t*v)
        if prefix_energy[w] or (decoder[0]+sum(v*int(x) for v,x in zip(decoder[1:],row))-target)%9:
            raise AssertionError('merged cell creates an invalid integer zero')
        covered.add((a,t,u,v))
    if len(covered)!=54:raise AssertionError('merged cell misses shared semantic inverse inputs')
    return dict(status='sat',variables=12,raw_input_variables=7,exposed_state_ports=5,hidden_auxiliaries=0,
        decoder_modulus=9,decoder_coefficients=decoder,high_digit_labels=delta,
        coefficients=assembled,conditional_coefficients=q,prefix_penalty_weight=weight,
        max_abs_coefficient=max(map(abs,assembled)),nonzero_coefficients=sum(v!=0 for v in assembled),coefficient_l1=sum(map(abs,assembled)),
        verification=dict(assignments=4096,semantic_shared_trit_groups=54,raw_zero_words=zeros.tolist(),
            minimum_invalid_energy=int(combined[combined!=0].min()),exact_integer_cube_verified=True),
        candidate_affine_243_variables=23,uniform_linear_recurrence_proved=False)


def search(seconds=60,seed_only=False):
    import gurobipy as gp
    if not 0<seconds<=120:raise ValueError('bounded single-thread window probe required')
    began=time.monotonic();inputs,_target,features,rhs,groups=prefix_table();report=dict(
        format='cryptoqubo.merged-ternary-inverse-cell.v1',status='unknown',trials=[],certificates=[],
        scope='Fixed low22-zero ANY product chart; all3^11 affine high labels, two exposed high ports weight3/3 modulo9; ANY54 shared trit semantics',
        coefficient_LP_has_no_artificial_box=True,individual_product_cells_not_required=True,uniform_linear_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('merged_high_label_and_witness_master',env=env) as master:
            master.Params.Threads=1;master.Params.SoftMemLimit=2;master.Params.FeasibilityTol=1e-9;master.Params.IntFeasTol=1e-9
            labels=master.addMVar(11,lb=0,ub=2,vtype=gp.GRB.INTEGER)
            chosen=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            first=master.addMVar(len(inputs),vtype=gp.GRB.BINARY);second=master.addMVar(len(inputs),vtype=gp.GRB.BINARY)
            carry=master.addMVar(len(inputs),lb=-16,ub=16,vtype=gp.GRB.INTEGER)
            for group in groups:master.addConstr(chosen[group].sum()==1)
            for i in range(len(inputs)):
                master.addGenConstrIndicator(chosen[i],True,features[i].astype(float)@labels+first[i]+second[i]-int(rhs[i])==3*carry[i])
            seed=tuple(map(int,(EXACT_SEED-LOW)//3))
            if seed_only:master.addConstr(labels==np.asarray(seed))
            labels.Start=np.asarray(seed);master.setObjective(0)
            for iteration in range(128):
                if time.monotonic()-began>seconds-2:report['stop_reason']='wall_budget';break
                master.Params.TimeLimit=min(3,seconds-(time.monotonic()-began)-1);master.optimize()
                if not master.SolCount:
                    report['master_status']=int(master.Status)
                    report['status']='numeric_no_chart_in_specified_merged_grammar_not_global_UNSAT' if master.Status==gp.GRB.INFEASIBLE else 'unknown_master_limit'
                    break
                delta=tuple(map(int,np.rint(labels.X)));selected_inputs=np.flatnonzero(chosen.X>.5)
                selected=[4*int(i)+int(round(first.X[i]))+2*int(round(second.X[i])) for i in selected_inputs]
                bits,matrix,valid,_groups=conditional_table(delta)
                if len(selected)!=54 or not np.all(valid[selected]):raise AssertionError('exact master witness audit failed')
                with gp.Model('unbounded_merged_quadratic_separator',env=env) as model:
                    model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2;model.Params.TimeLimit=.5
                    model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1
                    q=model.addMVar(79,lb=-gp.GRB.INFINITY)
                    inequalities=model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    zero_equations=model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(54))
                    model.setObjective(0);model.optimize();proof=None
                    trial=dict(iteration=iteration,high_digit_labels=delta,selected_rows=selected,lp_status=int(model.Status))
                    if model.Status==gp.GRB.INFEASIBLE:
                        proof=recover_conditional_farkas(inequalities.FarkasDual,zero_equations.FarkasDual,matrix,(~valid).astype(int),selected)
                        if proof is not None:trial['exact_row_contradiction']=proof
                    report['trials'].append(trial)
                    if model.SolCount:
                        for candidate in common_denominator_candidates(q.X,matrix[selected],denominator_limit=1024,maximum=10**6):
                            cert=verify_and_extend(tuple(map(int,candidate)),delta)
                            if cert is not None:
                                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-began);return report
                        trial['real_coefficients']=q.X.tolist();report['status']='real_chart_found_integer_recovery_pending';break
                if proof is None:
                    report['status']='unknown_subproblem_without_exact_cut';break
                supported={row for row,_weight in proof['zero_weights']};different=0
                for i,w in zip(selected_inputs,selected):
                    if w not in supported:continue
                    different+=1-chosen[int(i)]
                    different+=1-first[int(i)] if w&1 else first[int(i)]
                    different+=1-second[int(i)] if w&2 else second[int(i)]
                active=master.addVar(vtype=gp.GRB.BINARY);master.addConstr(active>=1-different)
                for row,_weight in proof['inequality_weights']:
                    i=row//4;code=row%4;digit=(code&1)+(code>>1)
                    quotient=master.addVar(lb=-16,ub=16,vtype=gp.GRB.INTEGER)
                    master.addGenConstrIndicator(active,True,features[i].astype(float)@labels+digit-int(rhs[i])==3*quotient)
                trial['cut_scope']='Exact cross-label necessary validity for all positive Farkas rows'
    report['seconds']=time.monotonic()-began;return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--seed-only',action='store_true');p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();r=search(a.seconds,a.seed_only);atomic_json(a.output,r)
    print({key:r[key] for key in ('status','seconds')})
