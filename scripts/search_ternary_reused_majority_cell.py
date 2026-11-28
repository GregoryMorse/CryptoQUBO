#!/usr/bin/env python3
"""Exact GF3 Boolean-coordinate synthesis while reusing known majority ports.

First exhaust the tiny affine space: F=offset+linear(raw,known_majorities)+Z
mod3, with Z Boolean on ALL32 inputs. Then one-shot unbounded real quadratic
feasibility for each fixed MULTI-OUTPUT graph. Existing majority outputs are
resynthesized together with Z, not treated as free or omitted constraints.
This only solves precision3; a wider inverse coefficient may need precision9.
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
from scripts.probe_centered_prime_square_labels import affine_solutions


def binary_residual_coordinates(known_count=1,kind='product'):
    if known_count not in (0,1,2) or kind not in ('product','square_control'):
        raise ValueError('small fixed family required')
    raw=((np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1)
    a,b,c,d,e=raw.T
    known=np.column_stack(((a+b+c>=2),(a+d+e>=2)))[:,:known_count].astype(np.int64)
    target=(1-2*a)*(b+c-1)*((d+e-1) if kind=='product' else (b+c-1))
    features=np.column_stack((np.ones(32,dtype=np.int64),raw,known))
    indices=np.arange(3**features.shape[1],dtype=np.int64);quotient=indices.copy()
    labels=np.zeros((len(indices),features.shape[1]),dtype=np.int64)
    for column in range(features.shape[1]):labels[:,column]=quotient%3;quotient//=3
    residue=(target[None,:]-labels@features.T)%3
    valid=np.all(residue<2,axis=1)
    candidates=[]
    for coefficients,truth in zip(labels[valid],residue[valid]):
        # For the81 application, a second known majority must actually be a
        # right radix port. Its coefficient is otherwise zero (a hidden aux).
        if known_count==2 and kind=='product' and coefficients[-1]==0:continue
        candidates.append(dict(decoder_coefficients=coefficients.tolist(),new_state_truth=truth.tolist()))
    return raw,known,target,candidates,len(indices),int(valid.sum())


def fixed_graph_table(known_count,truth):
    raw=((np.arange(32,dtype=np.int64)[:,None]>>np.arange(5))&1)
    a,b,c,d,e=raw.T
    known=np.column_stack(((a+b+c>=2),(a+d+e>=2)))[:,:known_count].astype(np.int64)
    width=6+known_count;words=np.arange(1<<width,dtype=np.int64)
    bits=((words[:,None]>>np.arange(width))&1)
    expected=np.column_stack((known,np.asarray(truth,dtype=np.int64)))
    valid=np.all(bits[:,5:]==expected[words&31],axis=1)
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(width),2)],np.ones(len(words),dtype=np.int64)))
    return matrix,valid


def lift_decoder_to_mod9(known_count,candidate,kind='product'):
    raw,known,target,_,_,_=binary_residual_coordinates(known_count,kind)
    matrix=np.column_stack((np.ones(32,dtype=np.int64),raw,known,candidate['new_state_truth']))
    low=np.asarray([*candidate['decoder_coefficients'],1],dtype=np.int64)
    difference=target-matrix@low
    if np.any(difference%3):raise AssertionError('candidate decoder is not correct mod3')
    for delta in affine_solutions(matrix,difference//3%3,3):
        lifted=(low+3*delta)%9
        if np.any((matrix@lifted-target)%9):raise AssertionError('decoder precision lift failed')
        return dict(precision9_possible=True,decoder_mod9=lifted.tolist())
    return dict(precision9_possible=False)


def verify_cell(q,known_count,truth):
    matrix,valid=fixed_graph_table(known_count,truth)
    if len(q)!=matrix.shape[1] or any(type(v) is not int for v in q):return None
    if max(map(abs,q))>10**7:raise ValueError('safe integer coefficient guard exceeded')
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy[valid]!=0) or np.any(energy[~valid]<1):return None
    return dict(coefficients=q,max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),
        coefficient_l1=sum(map(abs,q)),existing_majority_ports=known_count,new_exposed_ports=1,
        verification=dict(entire_integer_cube=True,assignments=len(valid),zero_words=np.flatnonzero(energy==0).tolist(),
            input_fibers=int(valid.sum()),minimum_invalid_energy=int(energy[~valid].min())))


def search(known_count=1,kind='product',seconds=30):
    import gurobipy as gp
    started=time.monotonic();raw,known,target,candidates,total,boolean_count=binary_residual_coordinates(known_count,kind)
    report=dict(format='cryptoqubo.ternary-reused-majority-cell.v1',kind=kind,known_count=known_count,
        status='exact_no_binary_residual_in_fixed_affine_span' if not candidates else 'unknown',
        affine_coefficient_count=total,boolean_residual_candidates=boolean_count,
        nonzero_radix_port_candidates=len(candidates),coefficient_field=3,known_state_truth='maj(a,b,c); then maj(a,d,e)',
        scope='fixed balanced trit inputs, specified known majority outputs, one new Boolean radix port',
        coordinate_enumeration_complete=True,quadratic_trials=[],certificates=[],uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for candidate in candidates:
            if time.monotonic()-started>=seconds:break
            truth=candidate['new_state_truth'];matrix,valid=fixed_graph_table(known_count,truth)
            with gp.Model('joint_known_majority_and_new_boolean_port',env=env) as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(2,max(.1,seconds-(time.monotonic()-started)))
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize()
                trial=dict(decoder_coefficients=candidate['decoder_coefficients'],lp_status=int(model.Status))
                report['quadratic_trials'].append(trial)
                if not model.SolCount:continue
                values=q.X
            for coefficients in common_denominator_candidates(values,matrix[valid],denominator_limit=1024,maximum=10**6):
                cell=verify_cell(tuple(map(int,coefficients)),known_count,truth)
                if cell is not None:
                    cell.update(candidate,coefficient_order='linears, lexicographic quadratic pairs, constant LAST',
                        kind=kind,coefficient_optimization_done=False)
                    cell.update(lift_decoder_to_mod9(known_count,candidate,kind))
                    report.update(status='sat',certificates=[cell],seconds=time.monotonic()-started)
                    return report
    report['quadratic_trial_count']=len(report['quadratic_trials']);report['seconds']=time.monotonic()-started
    if candidates and len(report['quadratic_trials'])==len(candidates):
        report['status']='all_fixed_binary_charts_tested_without_verified_cell'
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--known-count',type=int,choices=(0,1,2),default=1)
    parser.add_argument('--kind',choices=('product','square_control'),default='product')
    parser.add_argument('--seconds',type=float,default=30);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=search(args.known_count,args.kind,args.seconds)
    atomic_json(args.output,result);print({k:result[k] for k in ('kind','known_count','status','boolean_residual_candidates','seconds')})
