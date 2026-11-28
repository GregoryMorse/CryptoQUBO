#!/usr/bin/env python3
"""After exact alias-cell feasibility: fixed-zero-chart maxQ, nnz, L1 polish."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_ternary_alias_reuse_cell import relation_table,verify_alias_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,score


def polish(certificate,seconds=25):
    import gurobipy as gp
    started=time.monotonic();known=certificate['existing_majority_ports'];decoder=certificate['decoder_coefficients']
    incumbent=verify_alias_cell(tuple(certificate['coefficients']),known,decoder)
    if incumbent is None:raise ValueError('source cell failed independent integer audit')
    matrix,valid,groups=relation_table(known,decoder)
    zeros=incumbent['verification']['raw_zero_words'];stages=[]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('known_feasible_trit_alias_cell_lexicographic_polish',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=2
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.NumericFocus=2
            q=model.addMVar(matrix.shape[1],lb=-incumbent['max_abs_coefficient'],ub=incumbent['max_abs_coefficient'],vtype=gp.GRB.INTEGER)
            q.Start=incumbent['coefficients']
            model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
            model.addMConstr(matrix[zeros].astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeros)))
            norm=model.addVar(lb=0,ub=incumbent['max_abs_coefficient']);norm.Start=incumbent['max_abs_coefficient']
            model.addConstr(q<=norm);model.addConstr(q>=-norm);model.setObjective(norm)
            for stage in ('maxQ','nnz','L1'):
                remaining=seconds-(time.monotonic()-started)
                if remaining<=.2:break
                model.Params.TimeLimit=remaining if stage=='L1' else min(8,remaining)
                model.optimize();stages.append(dict(stage=stage,status=int(model.Status),optimal=model.Status==gp.GRB.OPTIMAL))
                if model.SolCount:
                    checked=verify_alias_cell(tuple(int(round(v)) for v in q.X),known,decoder)
                    if checked is not None and score(checked['coefficients'])<=score(incumbent['coefficients']):incumbent=checked
                if stage=='maxQ':
                    cap=incumbent['max_abs_coefficient'];model.addConstr(q<=cap);model.addConstr(q>=-cap)
                    support=model.addMVar(len(incumbent['coefficients']),vtype=gp.GRB.BINARY)
                    model.addConstr(q<=cap*support);model.addConstr(q>=-cap*support);model.setObjective(support.sum())
                elif stage=='nnz':
                    model.addConstr(support.sum()<=incumbent['nonzero_coefficients'])
                    absolute=model.addMVar(len(incumbent['coefficients']),lb=0)
                    model.addConstr(absolute>=q);model.addConstr(absolute>=-q);model.setObjective(absolute.sum())
    incumbent.update(source='round156/two.json:feasibility-first,fixed-zero-chart-polish',
        polish_scope='preserves every original valid zero alias; not global over all decoders/charts',polish_stages=stages)
    return dict(status='sat',format='cryptoqubo.polished-trit-alias-cell.v1',certificates=[incumbent],seconds=time.monotonic()-started)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--seconds',type=float,default=25)
    args=parser.parse_args();source=json.loads(args.source.read_text());result=polish(source['certificates'][0],args.seconds)
    atomic_json(args.output,result);cell=result['certificates'][0]
    print(dict(status=result['status'],maxQ=cell['max_abs_coefficient'],nnz=cell['nonzero_coefficients'],L1=cell['coefficient_l1']))
