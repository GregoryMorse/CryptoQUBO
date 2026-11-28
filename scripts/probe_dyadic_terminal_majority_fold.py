#!/usr/bin/env python3
"""Test a precise one-state deletion in the finite modulus4096 majority chart.

Mc=Maj(a,b,c), Md=Maj(a,b,D): F=Mc+D-Md is Boolean. At weight2048,
2048(Mc+Md)+3072D == 2048F+1024D (mod4096). The identity alone does
NOT give a quadratic separator. First test the necessary affine threshold
row for F on every original unit witness. A verified nonnegative Farkas
combination proves failure of this fixed retained coordinate chart only.
If that gate passes, synthesize exact contextual relation cells LP first.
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
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,features,rational_integer_candidate


GATES=((0,1,2),(0,1,3),(0,1,4),(0,1,5),(0,1,6),(0,2,3),(0,2,5),(1,2,4),
       (3,4,11),(0,1,7),(0,2,6),(0,3,5),(0,3,19))
CONTEXT=(1,2,3,4,5,6,7,9,10)


def source_table(raw_width=11):
    if raw_width not in (8,11):raise ValueError('finite dyadic raw width required')
    words=np.arange(1<<raw_width,dtype=np.uint64)
    raw=((words[:,None]>>np.arange(raw_width,dtype=np.uint64))&1).astype(np.int64)
    values=[raw[:,i] for i in range(raw_width)];states=[]
    # Signal indices in GATES use physical old-left numbering: raw0..10,
    # then gate states11..23. The local8-bit table omits unrelated high bits.
    signal={i:raw[:,i] for i in range(raw_width)}
    for j,inputs in enumerate(GATES):
        state=(sum(signal[i] for i in inputs)>=2).astype(np.int64)
        signal[11+j]=state;states.append(state)
    states=np.column_stack(states)
    fold=states[:,11]+states[:,8]-states[:,12]
    if not np.all((fold==0)|(fold==1)):raise AssertionError('terminal fold is not Boolean')
    if np.any((2048*(states[:,11]+states[:,12])+3072*states[:,8]-2048*fold-1024*states[:,8])%4096):
        raise AssertionError('terminal half-weight identity failed')
    return raw,states,fold


def threshold_rows(bits,labels):
    bits=np.asarray(bits,dtype=np.int64);labels=np.asarray(labels,dtype=np.int64)
    if not np.all((bits==0)|(bits==1)) or not np.all((labels==0)|(labels==1)):
        raise ValueError('Boolean classifier chart required')
    return (2*labels[:,None]-1)*np.column_stack((np.ones(len(bits),dtype=np.int64),bits))


def verify_threshold_obstruction(rows,weights):
    weights=tuple(weights)
    if len(weights)!=len(rows) or any(type(v) is not int or v<0 for v in weights) or not any(weights):return None
    if np.any(np.asarray(rows,dtype=np.int64).T@np.asarray(weights,dtype=np.int64)):return None
    return dict(exact_nonnegative_integer_Farkas_certificate=True,positive_rhs_sum=sum(weights),
        row_weights=[(i,v) for i,v in enumerate(weights) if v],
        weighted_affine_rows_sum_to_zero=True,
        scope='This supplied deterministic Boolean coordinate chart only; not all radices or all QUBOs')


def classifier(raw,states,fold,env,seconds=8):
    import gurobipy as gp
    # All retained old states0..10 and ALL eleven raw inputs. Raw copies
    # contain the same source values, so no affine feature is omitted.
    rows=threshold_rows(np.column_stack((raw,states[:,:11])),fold)
    report=dict(status='unknown',rows=len(rows),features=rows.shape[1],
        condition='Necessary conditional-flip slope of F, not sufficient QUBO feasibility')
    with gp.Model('terminal_F_necessary_threshold',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
        model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=seconds;model.Params.InfUnbdInfo=1
        coef=model.addMVar(rows.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(rows.astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(len(rows)))
        model.setObjective(0);model.optimize();report['numeric_status']=int(model.Status)
        if model.SolCount:
            absolute=model.addMVar(rows.shape[1],lb=0)
            model.addConstr(absolute>=coef);model.addConstr(absolute>=-coef)
            model.setObjective(absolute.sum());model.optimize()
            for candidate in common_denominator_candidates(coef.X,np.zeros((0,rows.shape[1]),dtype=np.int64),denominator_limit=256,maximum=10000):
                if np.all(rows@np.asarray(candidate)>=1):
                    report.update(status='threshold_sat',integer_classifier=candidate,
                        exact_integer_margin=int((rows@np.asarray(candidate)).min()),
                        supported_retained_state_indices=[i for i,v in enumerate(candidate[1+raw.shape[1]:]) if v]);break
        elif model.Status==gp.GRB.INFEASIBLE:
            dual=np.abs(np.asarray(model.getAttr('FarkasDual'),dtype=float))
            integer=rational_integer_candidate(dual,maximum=10**6)
            proof=verify_threshold_obstruction(rows,integer) if integer is not None else None
            if proof is not None:report.update(status='exact_fixed_chart_threshold_unsat',certificate=proof)
    return report


def relation_geometry(context):
    raw,states,fold=source_table(8)
    outputs=np.column_stack((states[:,0],states[:,8],fold,*(states[:,j] for j in context)))
    width=8+outputs.shape[1]
    if width>14:raise ValueError('finite six-state contextual cell budget exceeded')
    bits,matrix=features(np.arange(1<<width,dtype=np.uint64),width)
    zeros=np.asarray(np.column_stack((raw,outputs))@np.asarray([1<<i for i in range(width)]),dtype=np.int64)
    valid=np.zeros(1<<width,dtype=bool);valid[zeros]=True
    return bits,matrix,valid,zeros


def verify_cell(q,matrix,valid):
    if len(q)!=matrix.shape[1] or any(type(v) is not int for v in q) or max(map(abs,q))>10000:return None
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy[valid]) or np.any(energy[~valid]<1):return None
    return dict(exact_integer_cube_verified=True,assignments=len(matrix),
        expected_raw_zero_words=np.flatnonzero(valid).tolist(),
        minimum_invalid_energy=int(energy[~valid].min()),coefficient_solver_used_for_discovery=True)


def contextual_cell(context,env,seconds=2):
    import gurobipy as gp
    bits,matrix,valid,zeros=relation_geometry(context);n=bits.shape[1]
    row=dict(status='unknown',context_gate_indices=context,cell_variables=n,
        replaces_old_gate_indices=sorted({0,8,11,12,*context}),net_global_variables_removed=1,
        artificial_coefficient_box=False)
    best=None
    with gp.Model('terminal_fold_contextual_cell',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
        model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=seconds
        coef=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(matrix.astype(float),coef,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
        model.addMConstr(matrix[zeros].astype(float),coef,gp.GRB.EQUAL,np.zeros(len(zeros)))
        model.setObjective(0);model.optimize();row['feasibility_numeric_status']=int(model.Status)
        for stage in ('feasibility','LP_maxQ'):
            if not model.SolCount:break
            for q in common_denominator_candidates(coef.X,matrix[zeros],denominator_limit=256,maximum=10000):
                proof=verify_cell(q,matrix,valid)
                if proof is not None and (best is None or max(map(abs,q))<max(map(abs,best))):best=q
            if stage=='feasibility':
                maximum=model.addVar(lb=0);model.addConstr(coef<=maximum);model.addConstr(coef>=-maximum)
                model.setObjective(maximum);model.optimize();row['norm_numeric_status']=int(model.Status)
            else:break
    if best is not None:row.update(status='sat',coefficients=best,verification=verify_cell(best,matrix,valid))
    return row


def probe(output,seconds=75):
    import gurobipy as gp
    if not 0<seconds<=90:raise ValueError('finite terminal fold probe required')
    began=time.monotonic();raw,states,fold=source_table()
    problem,encoding=direct_power_two_majority_dag_qubo_r12_auxfree()
    if encoding.n!=35 or len(encoding.zero_witnesses)!=2048:raise AssertionError('source chart changed')
    for word,(semantic,bits,aux) in enumerate(encoding.zero_witnesses):
        if tuple(bits[:11])!=tuple(raw[word]) or tuple(bits[11:24])!=tuple(states[word]):
            raise AssertionError('independent terminal trace differs from verified source program')
    report=dict(format='cryptoqubo.dyadic-terminal-half-weight-fold.v1',status='running',
        modulus=4096,source_variables=35,proposed_variables=34,public_catalog_mutated=False,
        exact_algebraic_fold_verified_on_all2048_unit_inputs=True,windows=[],
        uniform_linear_recurrence_proved=False,global_radix_minimality_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        necessary=classifier(raw,states,fold,env);report['necessary_threshold']=necessary
        atomic_json(output,report)
        if necessary['status']=='threshold_sat':
            support=set(necessary['supported_retained_state_indices'])&set(CONTEXT)
            contexts=[c for k in range(4) for c in itertools.combinations(CONTEXT,k)]
            contexts.sort(key=lambda c:(not support<=set(c),len(c),c))
            for context in contexts:
                remaining=seconds-(time.monotonic()-began)
                if remaining<=2:break
                row=contextual_cell(context,env,min(2,remaining-1));report['windows'].append(row)
                report['seconds']=time.monotonic()-began;atomic_json(output,report)
                if row['status']=='sat':report['best_cell']=row;break
    report.update(status='complete',seconds=time.monotonic()-began)
    atomic_json(output,report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path);parser.add_argument('--seconds',type=float,default=75)
    args=parser.parse_args();r=probe(args.output,args.seconds)
    print(dict(status=r['status'],seconds=r['seconds'],necessary=r['necessary_threshold']['status'],
        cells_tested=len(r['windows']),cell_found='best_cell' in r))
