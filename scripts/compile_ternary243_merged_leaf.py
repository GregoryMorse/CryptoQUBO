#!/usr/bin/env python3
"""Polish a verified merged cell and independently audit its 23-port243 leaf.

This finite constructor preserves both affine offsets and every actual state
as a nonzero radix port. It does not assert an all-width recurrence. The
25-port zero-offset wrapper exceeds the unchanged24-port density threshold,
so this script never promotes it into the primary zero-offset catalog.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_qubo import _assemble_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.search_ternary_merged_inverse_cell import complete_geometry
from scripts.search_ternary_merged_weighted_cell import nonzero_inverse_ports
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit


def verify_full_cell(q,decoder):
    if (len(q)!=79 or len(decoder)!=13 or any(type(v) is not int for v in (*q,*decoder))
            or max(map(abs,q))>10000 or any(not 0<=v<9 for v in decoder)
            or not nonzero_inverse_ports(decoder[:11])):
        raise ValueError('finite exact nonzero-port cell required')
    bits,matrix,prefix=complete_geometry()
    a,b,c,d,e,f,g=bits[:,:7].T;s=1-2*a;t=b+c-1;u=d+e-1;v=f+g-1
    target=s*(2*t*u+3*u*u+6*t*v)
    valid=(prefix==0)&((decoder[0]+bits@np.asarray(decoder[1:])-target)%9==0)
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1):
        raise AssertionError('full cell violates exact energy separation')
    zeros=np.flatnonzero(energy==0)
    covered={(int(a[w]),int(t[w]),int(u[w]),int(v[w])) for w in zeros}
    if covered!=set(itertools.product((0,1),(-1,0,1),(-1,0,1),(-1,0,1))):
        raise AssertionError('full cell misses an actual shared inverse input')
    return dict(assignments=4096,semantic_shared_trit_groups=54,raw_zero_words=zeros.tolist(),
                minimum_invalid_energy=int(energy[~valid].min()),exact_integer_cube_verified=True),valid


def compile_leaf(q,decoder,target=1):
    audit,_valid=verify_full_cell(q,decoder)
    m=243;target%=m
    if math.gcd(target,m)!=1:
        raise ValueError('finite unit-only construction requires a unit target')
    n=23;raw=9;nodes=(*range(raw,raw+7),*range(18,23))
    linear=[1]*18+[0]*5;pairs={(i,raw+i):-2 for i in range(raw)}
    for node,value in zip(nodes,q[:12]):
        linear[node]+=value
    for (i,j),value in zip(itertools.combinations(nodes,2),q[12:-1]):
        pairs[i,j]=pairs.get((i,j),0)+value
    assembled=tuple(_assemble_coefficients(n,0,linear,pairs,q[-1]))
    left=(241,3,3,9,9,27,27,81,81)
    right=[61,123,123,234,234,216,216,162,162,180,0,0,0,0]
    output_nodes=(0,1,2,3,4,5,6,9,10,11,12,13)
    for node,value in zip(output_nodes,decoder[1:]):
        right[node]=(right[node]+27*value)%m
    lo=124;ro=(238+27*decoder[0])%m
    right=tuple(target*v%m for v in right);ro=target*ro%m
    if any(not 0<w<m for w in (*left,*right)):
        raise AssertionError('merged state became a hidden zero-weight auxiliary')
    witnesses=[];covered=set()
    for word in audit['raw_zero_words']:
        cell=tuple(word>>i&1 for i in range(12))
        for h,i in itertools.product((0,1),repeat=2):
            original=(*cell[:7],h,i);bits=(*original,*original,*cell[7:])
            x=(lo+sum(w*b for w,b in zip(left,bits[:9])))%m
            y=(ro+sum(w*b for w,b in zip(right,bits[9:])))%m
            if x*y%m!=target:
                raise AssertionError('merged-cell inverse polynomial failed')
            packed=sum(b<<j for j,b in enumerate(bits));witnesses.append(packed);covered.add((x,y))
    expected={(u,target*pow(u,-1,m)%m) for u in range(m) if math.gcd(u,m)==1}
    if covered!=expected:
        raise AssertionError('assembled243 leaf omits a unit inverse pair')
    _c,lin,pair=_zero_auxiliary_terms(assembled,n)
    fields=[2*v for v in lin];degrees=[0]*n
    for (i,j),value in pair.items():
        if value:
            fields[i]+=value;fields[j]+=value;degrees[i]+=1;degrees[j]+=1
    return dict(status='sat',mode='product',modulus=m,target=target,variables=n,existing_variables=n,
                auxiliary_bits=0,left_offset=lo,left_basis=left,right_offset=ro,right_basis=right,
                coefficients=assembled,max_abs_coefficient=max(map(abs,assembled)),
                nonzero_coefficients=sum(v!=0 for v in assembled),coefficient_l1=sum(map(abs,assembled)),
                source='finite solver-free composition of exact merged W-mod9 cell and nine copy penalties',
                decoder_coefficients=decoder,merged_cell_coefficients=q,cell_verification=audit,
                expected_raw_zero_words=sorted(witnesses),semantic_unit_pairs=162,
                raw_input_aliases_need_not_all_be_accepted=True,uniform_linear_recurrence_proved=False,
                global_variable_minimality_proved=False,
                zero_offset_wrapper_disposition='25 ports exceed unchanged24 density ceiling; not primary-cache eligible',
                logical_Ising_metrics=dict(max_abs_h=max(map(abs,fields))/4,
                    max_abs_J=max(map(abs,pair.values()))/4,interaction_edges=sum(v!=0 for v in pair.values()),
                    maximum_degree=max(degrees)))


def polish_cell(q,decoder,seconds=15):
    import gurobipy as gp
    if not 0<seconds<=30:
        raise ValueError('finite single-thread cell polish required')
    audit,valid=verify_full_cell(q,decoder);zeros=audit['raw_zero_words']
    _bits,matrix,_prefix=complete_geometry();best=tuple(q);began=time.monotonic()
    report=dict(fixed_zero_chart=True,global_coefficient_optimality_proved=False,
                feasibility_already_exactly_verified=True,initial_maxQ=max(map(abs,q)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('merged_cell_continuous_norm',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
            model.Params.TimeLimit=min(5,seconds);model.Params.FeasibilityTol=1e-9
            coefficients=model.addMVar(79,lb=-gp.GRB.INFINITY)
            bound=model.addVar(lb=0)
            model.addConstr(coefficients<=bound);model.addConstr(coefficients>=-bound)
            model.addMConstr(matrix.astype(float),coefficients,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
            model.addMConstr(matrix[zeros].astype(float),coefficients,gp.GRB.EQUAL,np.zeros(len(zeros)))
            model.setObjective(bound);model.optimize();report['LP_status']=int(model.Status)
            if model.SolCount:
                report['LP_maxQ']=float(bound.X)
                for candidate in common_denominator_candidates(coefficients.X,matrix[zeros],denominator_limit=1024,maximum=10000):
                    candidate=tuple(map(int,candidate))
                    try:
                        verify_full_cell(candidate,decoder)
                    except (ValueError,AssertionError):
                        continue
                    if (max(map(abs,candidate)),sum(v!=0 for v in candidate),sum(map(abs,candidate))) < (max(map(abs,best)),sum(v!=0 for v in best),sum(map(abs,best))):
                        best=candidate
        remaining=seconds-(time.monotonic()-began)
        if remaining>1:
            with gp.Model('merged_cell_integer_norm',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.TimeLimit=remaining
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                cap=max(map(abs,best))
                coefficients=model.addMVar(79,lb=-cap,ub=cap,vtype=gp.GRB.INTEGER)
                bound=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER)
                model.addConstr(coefficients<=bound);model.addConstr(coefficients>=-bound)
                model.addMConstr(matrix.astype(float),coefficients,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[zeros].astype(float),coefficients,gp.GRB.EQUAL,np.zeros(len(zeros)))
                coefficients.Start=np.asarray(best);bound.Start=cap
                model.setObjective(bound);model.optimize();report['integer_status']=int(model.Status)
                report['numeric_fixed_chart_integer_bound']=float(model.ObjBound)
                if model.SolCount:
                    candidate=tuple(map(int,np.rint(coefficients.X)))
                    verify_full_cell(candidate,decoder)
                    if max(map(abs,candidate))<=max(map(abs,best)):
                        best=candidate
    report.update(final_maxQ=max(map(abs,best)),seconds=time.monotonic()-began)
    return best,report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--polish-seconds',type=float,default=15)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    source=json.loads(args.source.read_text())['certificates'][0]
    q=tuple(source['coefficients']);decoder=tuple(source['decoder_coefficients'])
    verify_full_cell(q,decoder)
    q,polish=polish_cell(q,decoder,args.polish_seconds)
    row=compile_leaf(q,decoder);row['coefficient_polish']=polish
    row['verification']=exact_sparse_affine_audit(row,maximum_width=24)
    if row['verification']['all_zero_words']!=row['expected_raw_zero_words']:
        raise AssertionError('independent8388608-cube audit disagrees with compositional zeros')
    row['verification']['independent_compositional_zero_set_agrees']=True
    atomic_json(args.output,row)
    print({key:row[key] for key in ('modulus','variables','max_abs_coefficient','nonzero_coefficients','logical_Ising_metrics')})
