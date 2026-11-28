#!/usr/bin/env python3
"""Reusable LP descent on the actual ANY-parity zero-fiber deficit.

The cone E(valid)>=0 and E(invalid)>=1 is fixed. Minimize the sum of the
currently selected valid energies, then switch to each cheaper valid code.
This is a heuristic concave minimization, NOT a global optimum or UNSAT
proof. Simplex bases can be reused because only the objective changes.
Every accepted zero-deficit point is integer recovered and fully audited.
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
from scripts.search_functional_two_state_parity import (finite_case,selected_rows,
    normalize_fixed_chart,repair_cell,embed_shared,geometry)
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits


def valid_energy_columns(case,energy):
    rows=np.arange(case['rows']);values=np.asarray(energy).reshape(4,case['rows'])
    first=np.where(case['labels']==0,0,1)
    second=np.where(case['labels']==0,3,2) if case.get('output_rule','xor')=='xor' else first+2
    return np.column_stack((values[first,rows],values[second,rows]))


def cheaper_representatives(case,energy,selection,tolerance=1e-8):
    valid=valid_energy_columns(case,energy);new=np.asarray(selection,dtype=np.int64).copy()
    new[valid[:,1]<valid[:,0]-tolerance]=1
    new[valid[:,0]<valid[:,1]-tolerance]=0
    return new,valid


def normalize_gauge(selection):
    result=np.asarray(selection,dtype=np.int64).copy()
    return 1-result if result[0] else result


def start_choices(case,seed=0):
    rng=np.random.default_rng(seed);seen=set();raw=case['parents'][:,:8]
    signals=np.asarray([folded_bits(tuple(row)) for row in raw])
    def emit(u):
        selection=normalize_gauge(np.asarray(u,dtype=np.int64)^(case['labels'] if case.get('output_rule','xor')=='xor' else 0))
        signature=selection.tobytes()
        if signature in seen:return None
        seen.add(signature);return selection
    if case.get('carrier_hint') is not None:
        value=emit(case['carrier_hint'])
        if value is not None:yield 'natural_counter_carry',value
    for i in (17,18,19,16,*range(17)):
        value=emit(signals[:,i])
        if value is not None:yield f'signal_{i}',value
    for i,j in itertools.combinations(range(20),2):
        for name,u in (('xor',signals[:,i]^signals[:,j]),('and',signals[:,i]*signals[:,j]),
                       ('or',np.maximum(signals[:,i],signals[:,j]))):
            value=emit(u)
            if value is not None:yield f'{name}_{i}_{j}',value
    for i in range(1000):
        weights=rng.integers(-3,4,size=case['d']);field=case['parents']@weights
        threshold=float(np.quantile(field,rng.choice([.25,.5,.75])))
        value=emit(field>threshold)
        if value is not None:yield f'threshold_{i}',value


def descend(case,env,seconds=45,seed=0,checkpoint=None):
    import gurobipy as gp
    begin=time.monotonic();deadline=begin+seconds;records=[];seen=set()
    report=dict(status='unknown',trace=records,LPs=0,minimum_fiber_deficit=None,
        maximum_covered_parent_rows=0,global_optimality_proved=False,continuous_coefficients_unbounded=True)
    with gp.Model('functional_any_fiber_descent',env=env) as model:
        model.Params.Threads=1;model.Params.Method=0;model.Params.SoftMemLimit=1
        model.Params.FeasibilityTol=1e-9
        coef=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY)
        model.addMConstr(case['matrix'].astype(float),coef,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
        for name,initial in start_choices(case,seed):
            if time.monotonic()>=deadline:break
            selection=initial.copy();escapes=0
            for iteration in range(25):
                if time.monotonic()>=deadline:break
                signature=selection.tobytes()
                if signature in seen:break
                seen.add(signature);zeros,_=selected_rows(case,selection)
                objective=zeros.astype(np.int64).sum(axis=0)
                model.setObjective(objective.astype(float)@coef)
                model.Params.TimeLimit=max(.05,min(2,deadline-time.monotonic()));model.optimize();report['LPs']+=1
                if not model.SolCount:break
                energy=case['matrix']@coef.X
                updated,valid=cheaper_representatives(case,energy,selection)
                chosen=float(valid[np.arange(case['rows']),selection].sum())
                deficit=float(np.min(valid,axis=1).sum());covered=int(np.sum(np.min(valid,axis=1)<1e-7))
                report['minimum_fiber_deficit']=deficit if report['minimum_fiber_deficit'] is None else min(report['minimum_fiber_deficit'],deficit)
                report['maximum_covered_parent_rows']=max(report['maximum_covered_parent_rows'],covered)
                records.append(dict(start=name,iteration=iteration,selected_deficit=chosen,fiber_deficit=deficit,
                    zero_covered_rows=covered,simplex_iterations=float(model.IterCount),numeric_status=int(model.Status)))
                if deficit<1e-7:
                    # Do not gauge-flip the labels here: this point already
                    # exposes updated labels. Exact recovery is the SAT gate.
                    result=normalize_fixed_chart(case,updated,env,coef.X)
                    if result['status']=='integer_functional_sat':
                        report.update(status='integer_functional_sat',result=result,seconds=time.monotonic()-begin)
                        if checkpoint:checkpoint(report)
                        return report
                if checkpoint and report['LPs']%20==0:checkpoint(report)
                if np.array_equal(updated,selection):
                    if escapes>=3:break
                    # Perturb the closest competing code choices, not an
                    # arbitrary maxQ coefficient vector. This is diversification.
                    order=np.argsort(np.abs(valid[:,1]-valid[:,0]));count=(1,4,16)[escapes]
                    updated[order[:count]]^=1;escapes+=1
                selection=normalize_gauge(updated)
    report['seconds']=time.monotonic()-begin
    if checkpoint:checkpoint(report)
    return report


def search(output,seconds,seed=0,control=False):
    import gurobipy as gp
    case=finite_case()
    if control:
        old=np.asarray([folded_bits(tuple(row)) for row in case['parents'][:,:8]])
        case.update(geometry(case['parents'],old[:,17]^old[:,18]))
    envelope=dict(format='cryptoqubo.functional-two-state-LP-descent.v1',control=control,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    def checkpoint(result):envelope['result']=result;atomic_json(output,envelope)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=descend(case,env,seconds,seed,checkpoint)
    if result['status']=='integer_functional_sat':
        q,audit=repair_cell(case,result['result']['coefficients']);envelope['cell_audit']=audit
        if not control:envelope['best_certificate']=embed_shared(case,q,audit)
        envelope['status']='verified_control' if control else 'verified_sat'
    else:envelope['status']='unknown'
    checkpoint(result)
    print({'status':envelope['status'],'LPs':result['LPs'],'minimum_fiber_deficit':result['minimum_fiber_deficit'],
        'maximum_covered_rows':result['maximum_covered_parent_rows'],'seconds':result['seconds'],
        'metrics':envelope.get('best_certificate',{}).get('metrics')},flush=True)
    return envelope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--seed',type=int,default=0);p.add_argument('--control',action='store_true')
    a=p.parse_args();search(a.output,a.seconds,a.seed,a.control)
