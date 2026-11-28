#!/usr/bin/env python3
"""Correct leaf-level maxQ/nnz/L1 polish of a verified243 chart portfolio.

Seven cell linears are shifted by +1 by factor-copy penalties. Optimizing
the cell alone can therefore mis-rank full encodings. Twenty fixed nonzeros
and L1=29 from the remaining copy terms are included in the exact score.
All original zero words are retained; every rounded integer incumbent is
independently checked before acceptance. Numeric status is not an exact
optimality certificate or an all-chart lower bound.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.compile_ternary243_merged_leaf import verify_full_cell,compile_leaf
from scripts.search_ternary_merged_inverse_cell import complete_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.wrap_affine_unit_leaf import exact_sparse_affine_audit

COPY_LINEAR_SHIFT=np.asarray((1,)*7+(0,)*72,dtype=np.int64)


def full_leaf_score(q):
    if len(q)!=79:
        raise ValueError('twelve-port relation coefficients required')
    shifted=np.asarray(q,dtype=np.int64)+COPY_LINEAR_SHIFT
    return max(2,int(np.max(np.abs(shifted)))),20+int(np.count_nonzero(shifted)),29+int(np.abs(shifted).sum())


def polish(q,decoder,env,seconds=4,*,geometry=None):
    import gurobipy as gp
    began=time.monotonic()
    if geometry is None:
        audit,valid=verify_full_cell(q,decoder)
        _bits,matrix,_prefix=complete_geometry();zeros=audit['raw_zero_words']
        validate=lambda candidate:verify_full_cell(candidate,decoder)
    else:
        matrix,valid,zeros,validate=geometry
        if matrix.shape!=(4096,79) or validate(q) is None:
            raise ValueError('independently verified twelve-port rechart geometry required')
    best=tuple(q);report=dict(initial_score=full_leaf_score(best),stages=[],
        objective_includes_copy_penalties=True,global_coefficient_optimality_proved=False,
        scope='Fixed original zero chart; variables first, assembled maxQ then nnz then L1')

    def accept(candidate,stage):
        nonlocal best
        candidate=tuple(map(int,candidate));energy=matrix@np.asarray(candidate,dtype=np.int64)
        if np.any(energy<(~valid).astype(int)) or np.any(energy[zeros]):
            stage['rounded_integer_oracle_failed']=True;return False
        if full_leaf_score(candidate)<full_leaf_score(best):
            best=candidate;stage['verified_improvement']=full_leaf_score(best);return True
        return False

    for name in ('LP_maxQ','integer_maxQ','integer_nnz','integer_L1'):
        remaining=seconds-(time.monotonic()-began)
        if remaining<=.15:
            break
        cap=full_leaf_score(best)[0];stage=dict(name=name)
        with gp.Model('assembled243_'+name,env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
            model.Params.TimeLimit=min(1,remaining);model.Params.FeasibilityTol=1e-9
            model.Params.IntFeasTol=1e-9
            integer=name!='LP_maxQ'
            coef=model.addMVar(79,lb=-cap-COPY_LINEAR_SHIFT,ub=cap-COPY_LINEAR_SHIFT,
                vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
            shifted=coef+COPY_LINEAR_SHIFT
            model.addMConstr(matrix.astype(float),coef,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
            model.addMConstr(matrix[zeros].astype(float),coef,gp.GRB.EQUAL,np.zeros(len(zeros)))
            coef.Start=np.asarray(best,dtype=float)
            if name.endswith('maxQ'):
                maximum=model.addVar(lb=2,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                model.addConstr(shifted<=maximum);model.addConstr(shifted>=-maximum)
                maximum.Start=cap;model.setObjective(maximum)
            else:
                nonzero=model.addMVar(79,vtype=gp.GRB.BINARY)
                model.addConstr(shifted<=cap*nonzero);model.addConstr(shifted>=-cap*nonzero)
                nonzero.Start=(np.asarray(best)+COPY_LINEAR_SHIFT!=0).astype(float)
                if name=='integer_nnz':
                    model.setObjective(nonzero.sum())
                else:
                    model.addConstr(nonzero.sum()<=full_leaf_score(best)[1]-20)
                    absolute=model.addMVar(79,lb=0,ub=cap)
                    model.addConstr(absolute>=shifted);model.addConstr(absolute>=-shifted)
                    absolute.Start=np.abs(np.asarray(best)+COPY_LINEAR_SHIFT)
                    model.setObjective(absolute.sum())
            model.optimize();stage['numeric_solver_status']=int(model.Status)
            if model.SolCount:
                if integer:
                    accept(np.rint(coef.X),stage)
                else:
                    for candidate in common_denominator_candidates(coef.X,matrix[zeros],denominator_limit=128,maximum=10000):
                        if accept(candidate,stage):
                            break
            report['stages'].append(stage)
    report.update(final_score=full_leaf_score(best),seconds=time.monotonic()-began)
    if validate(best) is None:
        raise AssertionError('final fixed-chart polish failed its independent integer oracle')
    return best,report


def polish_portfolio(source,output,seconds=55,per_parent=4):
    import gurobipy as gp
    if not 0<seconds<=90 or not 1<=per_parent<=10:
        raise ValueError('bounded portfolio coefficient polish required')
    began=time.monotonic();data=json.loads(source.read_text());rows=[]
    from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL
    published_score=full_leaf_score(TERNARY243_MERGED_CORRECTION_CELL)
    report=dict(format='cryptoqubo.ternary243-assembled-lex-polish.v1',status='running',
        source=str(source),parents=rows,primary_catalog_mutated=False,published_score=published_score,
        global_coefficient_optimality_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for parent in data['parents']:
            remaining=seconds-(time.monotonic()-began)
            if remaining<=2:
                break
            q,record=polish(tuple(parent['coefficients']),tuple(parent['decoder_coefficients']),env,min(per_parent,remaining-1))
            leaf=compile_leaf(q,tuple(parent['decoder_coefficients']))
            actual=(leaf['max_abs_coefficient'],leaf['nonzero_coefficients'],leaf['coefficient_l1'])
            if actual!=full_leaf_score(q):
                raise AssertionError('full assembled score differs from the technology objective')
            rows.append(dict(parent_id=parent['id'],coefficients=q,decoder_coefficients=parent['decoder_coefficients'],
                score=actual,coefficient_polish=record))
            report['seconds']=time.monotonic()-began;atomic_json(output,report)
    if not rows:
        raise ValueError('no verified parent available')
    best=min(rows,key=lambda row:tuple(row['score']))
    leaf=compile_leaf(tuple(best['coefficients']),tuple(best['decoder_coefficients']))
    leaf['verification']=exact_sparse_affine_audit(leaf,maximum_width=24)
    if leaf['verification']['all_zero_words']!=leaf['expected_raw_zero_words']:
        raise AssertionError('whole8388608-state audit disagrees with exact copy/cell composition')
    report.update(status='verified',best_certificate=leaf,best_score=best['score'],
        improves_published_incumbent=tuple(best['score'])<published_score,
        seconds=time.monotonic()-began)
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=55)
    parser.add_argument('--per-parent',type=float,default=4)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=polish_portfolio(args.source,args.output,args.seconds,args.per_parent)
    print({key:result[key] for key in ('status','seconds','best_score','improves_published_incumbent')})
