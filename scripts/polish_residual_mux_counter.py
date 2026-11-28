#!/usr/bin/env python3
"""Polish the complete eight-port mux/product/counter cell, not a branch mask."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.probe_dyadic_residual_branch_cells import branch_case
from compiler.zero_auxiliary_relation_qubo import ZeroAuxiliaryRelationQubo


def output_words():
    result=[]
    for word in range(32):
        d,e,f,g,h=((word>>j)&1 for j in range(5))
        product=d*e;count=h+g+product+(1-d)*f
        result.append(product+2*(count%2)+4*(count//2))
    return tuple(result)


def verify_coefficients(q):
    # Independent compiler evaluator uses constant-FIRST ordering; research
    # matrix uses constant-LAST. Convert explicitly rather than guessing.
    ordered=(int(q[-1]),*map(int,q[:-1]))
    values=ZeroAuxiliaryRelationQubo('sat',5,3,output_words(),ordered,
        max(map(abs,ordered)),sum(v!=0 for v in ordered),sum(map(abs,ordered)),
        1,None,0,'independent integer certificate')
    if not values.verify():raise ValueError('complete deterministic mux-counter audit failed')
    return values


def run(source,output,seconds=30):
    import gurobipy as gp
    data=json.loads(Path(source).read_text(encoding='utf-8'))
    incumbent=tuple(data['verified_branch']['coefficients']);verify_coefficients(incumbent)
    width=8;words=np.arange(256,dtype=np.uint64);_,matrix=features(words,width)
    expected=np.asarray(output_words());correct=(words>>5)==expected[words&31]
    rhs=(~correct).astype(float);started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.residual-mux-counter-polish.v1',public_catalog_mutated=False,
        full_inverse_leaf_constructed=False,phases=[],baseline_maxQ=max(map(abs,incumbent)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for integer in (False,True):
            with gp.Model('complete_mux_counter',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                bound=max(map(abs,incumbent));kind=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS
                q=model.addMVar(len(incumbent),lb=-bound,ub=bound,vtype=kind)
                radius=model.addVar(lb=0,ub=bound,vtype=kind)
                model.addConstr(q<=radius);model.addConstr(q>=-radius)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,rhs)
                model.addMConstr(matrix[correct].astype(float),q,gp.GRB.EQUAL,np.zeros(int(correct.sum())))
                if integer:q.Start=incumbent;radius.Start=bound
                model.setObjective(radius);model.Params.TimeLimit=max(.01,deadline-time.monotonic())
                model.optimize();phase=dict(integer=integer,status=int(model.Status))
                if model.SolCount:phase['radius']=float(radius.X)
                report['phases'].append(phase)
                if not integer:continue
                if model.SolCount:
                    candidate=tuple(map(int,np.rint(q.X)));verify_coefficients(candidate);incumbent=candidate
                if model.Status!=gp.GRB.OPTIMAL:break
                optimum=int(round(radius.X));model.addConstr(radius<=optimum)
                used=model.addMVar(len(incumbent),vtype=gp.GRB.BINARY)
                model.addConstr(q<=optimum*used);model.addConstr(q>=-optimum*used)
                model.setObjective(used.sum());model.Params.TimeLimit=max(.01,deadline-time.monotonic())
                model.optimize();report['phases'].append(dict(objective='nnz',status=int(model.Status)))
                if model.SolCount:
                    candidate=tuple(map(int,np.rint(q.X)));verify_coefficients(candidate);incumbent=candidate
                if model.Status!=gp.GRB.OPTIMAL:break
                model.addConstr(used.sum()<=int(round(used.X.sum())))
                absolute=model.addMVar(len(incumbent),lb=0)
                model.addConstr(absolute>=q);model.addConstr(absolute>=-q)
                model.setObjective(absolute.sum());model.Params.TimeLimit=max(.01,deadline-time.monotonic())
                model.optimize();report['phases'].append(dict(objective='L1',status=int(model.Status)))
                if model.SolCount:
                    candidate=tuple(map(int,np.rint(q.X)));verify_coefficients(candidate);incumbent=candidate
    record=verify_coefficients(incumbent).record()
    record.update(id='mux_counter_with_exposed_selected_product',
        ports=['d','e','f','g','h','D','S','C'],hidden_auxiliaries=0,
        relation='D=d*e; S+2*C=h+g+D+(1-d)*f',
        provenance='round233 exact residual cell, then full256row LP/ILP lex polish',
        integer_cube_assignments_verified=256)
    report.update(status='verified_cell',record=record,seconds=time.monotonic()-started,
        solver_lex_optimal=all(p['status']==2 for p in report['phases']) and len(report['phases'])==4)
    atomic_json(output,report)
    print(dict(status=report['status'],maxQ=record['maximum_absolute_coefficient'],
        nnz=record['nonzero_coefficients'],L1=record['l1_norm'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=30)
    a=p.parse_args();run(a.source,a.output,a.seconds)
