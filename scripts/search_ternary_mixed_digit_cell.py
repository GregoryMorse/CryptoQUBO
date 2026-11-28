#!/usr/bin/env python3
"""Tiny ANY-representative ternary mixed-digit cell search, feasibility first.

Five original inputs and three exposed output ports; no hidden auxiliaries.
The outputs decode as offset+popcount modulo3. All256 cube rows are present.
An all-valid-zeros LP is only a sufficient initial check, NEVER a negative
decision on the ANY problem. Real-coefficient joint indicators then choose
one zero in each input fiber. Only an independent integer audit certifies SAT.
"""
from __future__ import annotations

import argparse
from itertools import combinations
from fractions import Fraction
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def cell_table(kind,offset,outputs=3):
    if kind not in ('product','majority_residual') or outputs not in (2,3,4):
        raise ValueError('only the targeted five-input, two/three/four-output cells are supported')
    width=5+outputs
    words=np.arange(1<<width,dtype=np.int64)
    bits=((words[:,None]>>np.arange(width))&1).astype(np.int64)
    a,b,c,d,e=bits[:,:5].T
    target=(1-2*a)*(b+c-1)*(d+e-1)
    if kind=='majority_residual':target=target-1-a+b+c+d+e
    target%=3
    valid=(offset+bits[:,5:].sum(axis=1)-target)%3==0
    pairs=list(combinations(range(width),2))
    matrix=np.column_stack([bits,*[bits[:,i]*bits[:,j] for i,j in pairs],np.ones(len(bits),dtype=np.int64)])
    groups=[np.flatnonzero(valid & ((words&31)==input_word)) for input_word in range(32)]
    if any(not len(group) for group in groups):raise AssertionError('an input has no output code')
    return bits,matrix,valid,groups


def verify_integer_cell(coefficients,kind,offset,outputs=3):
    bits,matrix,valid,groups=cell_table(kind,offset,outputs)
    coefficients=tuple(coefficients)
    if len(coefficients)!=matrix.shape[1] or any(type(v) is not int for v in coefficients):
        raise ValueError('integer constant-LAST coefficient vector required')
    if max(map(abs,coefficients))>10**7:raise ValueError('integer audit coefficient guard exceeded')
    energy=matrix@np.asarray(coefficients,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[group])!=0 for group in groups):
        return None
    return dict(coefficients=coefficients,total_variables=5+outputs,hidden_auxiliaries=0,
        input_variables=5,exposed_output_ports=outputs,kind=kind,output_offset=offset,
        output_weights=[1]*outputs,output_modulus=3,
        max_abs_coefficient=max(map(abs,coefficients)),
        nonzero_coefficients=sum(v!=0 for v in coefficients),coefficient_l1=sum(map(abs,coefficients)),
        verification=dict(independent_entire_integer_cube=True,assignments=len(bits),
            input_fibers=len(groups),valid_alias_words=int(valid.sum()),
            all_zero_words=np.flatnonzero(energy==0).tolist(),
            minimum_invalid_energy=int(energy[~valid].min()),
            minimum_zero_aliases_per_input=min(int(np.count_nonzero(energy[group]==0)) for group in groups)))


def four_majority_control():
    """Reconstruct known four-output identity; exact control of this new oracle."""
    n=9;q=[0]*(n*(n+1)//2+1);pair_columns={pair:n+i for i,pair in enumerate(combinations(range(n),2))}
    for output,(v,w) in enumerate(((1,3),(1,4),(2,3),(2,4)),5):
        nodes=(0,v,w);q[output]+=3
        for pair in combinations(nodes,2):q[pair_columns[tuple(sorted(pair))]]+=1
        for i in nodes:q[pair_columns[i,output]]-=2
    result=verify_integer_cell(q,'majority_residual',0,4)
    if result is None:raise AssertionError('four-majority control failed')
    return result


def verify_forced_zero_farkas(certificate,kind,offset,outputs):
    """Exact coefficientwise contradiction, independent of a solver status."""
    _,matrix,valid,groups=cell_table(kind,offset,outputs)
    forced={int(group[0]) for group in groups if len(group)==1}
    aggregate=[0]*matrix.shape[1];rhs=0
    for word,value in certificate['inequality_weights']:
        if type(value) is not int or value<0 or not 0<=word<len(matrix):return False
        for column,entry in enumerate(matrix[word]):aggregate[column]+=value*int(entry)
        rhs+=value*int(not valid[word])
    for word,value in certificate['forced_zero_weights']:
        if word not in forced or type(value) is not int:return False
        for column,entry in enumerate(matrix[word]):aggregate[column]+=value*int(entry)
    return not any(aggregate) and rhs>0 and rhs==certificate['positive_rhs']


def forced_zero_farkas(kind,offset,outputs,threads=1):
    """ANY implies singleton-fiber zeros; seek a cap-free exact LP dual proof."""
    import gurobipy as gp
    _,matrix,valid,groups=cell_table(kind,offset,outputs)
    forced=[int(group[0]) for group in groups if len(group)==1]
    if not forced:return None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('necessary_singleton_fiber_zero_dual',env=env) as model:
            model.Params.Threads=threads;model.Params.Method=1;model.Params.TimeLimit=3
            model.Params.SoftMemLimit=2;model.Params.FeasibilityTol=1e-9
            multipliers=model.addMVar(len(matrix)+len(forced),lb=np.r_[np.zeros(len(matrix)),np.full(len(forced),-gp.GRB.INFINITY)])
            model.addMConstr(np.column_stack((matrix.T,matrix[forced].T)).astype(float),
                multipliers,gp.GRB.EQUAL,np.zeros(matrix.shape[1]))
            model.addConstr(np.r_[(~valid).astype(float),np.zeros(len(forced))]@multipliers==1)
            model.setObjective(0);model.optimize()
            if not model.SolCount:return None
            values=multipliers.X
    for limit in (64,1024,65536):
        fractions=[Fraction(float(v)).limit_denominator(limit) for v in values]
        denominator=math.lcm(*(v.denominator for v in fractions))
        weights=[int(v*denominator) for v in fractions]
        divisor=math.gcd(*weights) or 1;weights=[v//divisor for v in weights]
        certificate=dict(inequality_weights=[(i,v) for i,v in enumerate(weights[:len(matrix)]) if v],
            forced_zero_weights=[(word,v) for word,v in zip(forced,weights[len(matrix):]) if v],
            positive_rhs=sum(v*int(not valid[i]) for i,v in enumerate(weights[:len(matrix)])),
            coefficient_cap_required=False,any_representative_semantics=True)
        if verify_forced_zero_farkas(certificate,kind,offset,outputs):return certificate
    return None


def recover_point(values,matrix,valid,groups,kind,offset,outputs=3):
    energy=matrix@values
    if (np.any(energy<np.where(valid,0,1)-1e-6)
        or any(abs(float(energy[group].min()))>1e-6 for group in groups)):
        return None,None
    selected=[int(group[np.argmin(energy[group])]) for group in groups]
    for candidate in common_denominator_candidates(values,matrix[selected],denominator_limit=512,maximum=10**6):
        verified=verify_integer_cell(tuple(map(int,candidate)),kind,offset,outputs)
        if verified is not None:return verified,selected
    return None,selected


def search(kind,offset,seconds=60,threads=1,coefficient_box=1000,outputs=3,integer_coefficients=False):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    bits,matrix,valid,groups=cell_table(kind,offset,outputs)
    control=four_majority_control()
    report=dict(format='cryptoqubo.ternary-mixed-digit-cell-search.v1',kind=kind,offset=offset,
        status='unknown',exposed_output_ports=outputs,hidden_auxiliaries=0,
        scope='five fixed inputs, specified unit-weight ternary output ports and affine residual',
        integer_joint_coefficients=integer_coefficients,
        real_joint_coefficient_box=coefficient_box,feasibility_first=True,
        all_cube_rows=len(bits),valid_alias_words=int(valid.sum()),input_fibers=len(groups),
        control=dict(integer_verified=True,total_variables=control['total_variables'],
            maximum_coefficient=control['max_abs_coefficient']))
    necessary_negative=forced_zero_farkas(kind,offset,outputs,threads)
    if necessary_negative is not None:
        report.update(status='exact_no_cell_in_specified_decoder_family',
            exact_forced_singleton_zero_certificate=necessary_negative,
            coefficient_cap_required=False,seconds=time.monotonic()-started)
        return report
    print(dict(stage='all_valid_zeros_lp',kind=kind,offset=offset),flush=True)
    lp_values=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
        with gp.Model('ternary_mixed_digit_all_alias_lp',env=env) as model:
            model.Params.Threads=threads;model.Params.SoftMemLimit=2
            model.Params.Method=1;model.Params.TimeLimit=min(5,seconds/5)
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            model.addMConstr(matrix[~valid].astype(float),q,gp.GRB.GREATER_EQUAL,np.ones((~valid).sum()))
            model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
            model.setObjective(0);model.optimize()
            report['all_valid_zeros_lp_status']=int(model.Status)
            if model.SolCount:lp_values=q.X
    report['all_valid_zeros_lp_negative_is_not_any_unsat']=True
    selected=None;certificate=None;values=None
    if lp_values is not None:
        values=lp_values;certificate,selected=recover_point(values,matrix,valid,groups,kind,offset,outputs)
        if integer_coefficients and certificate is not None and certificate['max_abs_coefficient']>coefficient_box:
            certificate=None
    if values is None or certificate is None:
        print(dict(stage='any_representative_joint',kind=kind,offset=offset),flush=True)
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',threads);env.start()
            with gp.Model('ternary_mixed_digit_any_feasibility',env=env) as model:
                model.Params.Threads=threads;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                model.Params.IntegralityFocus=1;model.Params.NumericFocus=2
                model.Params.TimeLimit=max(.1,deadline-time.monotonic()-12)
                q=model.addMVar(matrix.shape[1],lb=-coefficient_box,ub=coefficient_box,
                    vtype=gp.GRB.INTEGER if integer_coefficients else gp.GRB.CONTINUOUS)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,np.where(valid,0.,1.))
                for i,group in enumerate(groups):
                    choices=model.addVars(len(group),vtype=gp.GRB.BINARY,name=f'w{i}')
                    model.addConstr(gp.quicksum(choices.values())==1)
                    for j,word in enumerate(group):
                        model.addGenConstrIndicator(choices[j],True,matrix[int(word)].astype(float)@q==0)
                model.setObjective(0);model.optimize()
                report['joint_status']=int(model.Status);report['joint_nodes']=float(model.NodeCount)
                if model.SolCount:
                    values=q.X;certificate,selected=recover_point(values,matrix,valid,groups,kind,offset,outputs)
                    report['numerical_incumbent_integer_verified']=certificate is not None
                elif model.Status==gp.GRB.INFEASIBLE:
                    report['status']='solver_infeasible_in_specified_integer_box' if integer_coefficients else 'solver_infeasible_in_specified_real_box'
                elif model.Status==gp.GRB.TIME_LIMIT:report['stop_reason']='time_limit_not_infeasibility'
                elif model.Status==gp.GRB.MEM_LIMIT:report['stop_reason']='solver_soft_memory_limit'
    # Coefficient minimization follows feasibility, on the found zero chart.
    if certificate is not None and selected is not None and deadline-time.monotonic()>1:
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.start()
            with gp.Model('ternary_mixed_digit_fixed_chart_norm',env=env) as model:
                model.Params.Threads=threads;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                model.Params.TimeLimit=max(.1,deadline-time.monotonic()-1)
                q=model.addMVar(matrix.shape[1],lb=-certificate['max_abs_coefficient'],
                    ub=certificate['max_abs_coefficient'],vtype=gp.GRB.INTEGER)
                norm=model.addVar(lb=0,ub=certificate['max_abs_coefficient'])
                q.Start=certificate['coefficients'];norm.Start=certificate['max_abs_coefficient']
                model.addConstr(q<=norm);model.addConstr(q>=-norm)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,np.where(valid,0.,1.))
                model.addMConstr(matrix[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                model.setObjective(norm);model.optimize();report['polish_status']=int(model.Status)
                if model.SolCount:
                    polished=verify_integer_cell(tuple(int(round(v)) for v in q.X),kind,offset,outputs)
                    if polished is not None and polished['max_abs_coefficient']<=certificate['max_abs_coefficient']:
                        certificate=polished
    if certificate is not None:report.update(status='sat',certificate=certificate)
    report['seconds']=time.monotonic()-started
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=('product','majority_residual'),required=True)
    parser.add_argument('--offset',type=int,choices=(0,1,2),default=0)
    parser.add_argument('--seconds',type=float,default=60);parser.add_argument('--threads',type=int,default=1)
    parser.add_argument('--coefficient-box',type=float,default=1000);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--outputs',type=int,choices=(2,3),default=3)
    parser.add_argument('--integer-coefficients',action='store_true')
    args=parser.parse_args()
    result=search(args.kind,args.offset,args.seconds,args.threads,args.coefficient_box,args.outputs,args.integer_coefficients)
    atomic_json(args.output,result);print({key:result[key] for key in ('kind','offset','status','seconds')})
