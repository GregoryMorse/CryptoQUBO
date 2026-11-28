#!/usr/bin/env python3
"""Polish the whole verified terminal-fold cell, LP-first, with lazy cuts.

Every20-bit cell assignment except the declared256 chart zeros must have
energy>=1. Unbounded-coefficient feasibility is already certified. Optimize
the ASSEMBLED34-variable norm, then recover exact integer candidates.
No full floating cube matrix, no new states and no all-width claim.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.dyadic_terminal_fold_qubo import verify_cell,global_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates,score


def violations(values,zeros,deadline):
    chosen=[];minimum=float('inf');complete=True
    for start in range(0,1<<20,16384):
        if time.monotonic()>=deadline:complete=False;break
        words=np.arange(start,min(start+16384,1<<20),dtype=np.uint64)
        _,matrix=features(words,20);energy=matrix@np.asarray(values)
        # Zero rows are not inequality candidates. Zero is a safe sentinel
        # for both floating LP points and exact integer coefficient vectors.
        valid=np.isin(words,zeros);deficit=1-energy;deficit[valid]=0
        minimum=min(minimum,float(energy[~valid].min()))
        bad=np.flatnonzero(deficit>1e-7)
        if len(bad):
            top=bad if len(bad)<=64 else bad[np.argpartition(deficit[bad],-64)[-64:]]
            chosen.extend((float(deficit[i]),int(words[i])) for i in top)
            chosen=sorted(chosen,reverse=True)[:256]
    return [w for _,w in chosen],minimum,complete


def polish(source,output,seconds=100):
    import gurobipy as gp
    begin=time.monotonic();deadline=begin+seconds
    envelope=json.loads(source.read_text());record=envelope['best_certificate']
    best=tuple(record['cell_coefficients']);audit=verify_cell(best)
    zeros=np.asarray(audit['zero_words'],dtype=np.uint64);_,zero=features(zeros,20)
    initial={int(w)^(1<<i) for w in zeros for i in range(20)}-set(map(int,zeros))
    known=set(initial);_,rows=features(np.asarray(sorted(initial),dtype=np.uint64),20)
    shifts=np.zeros(211);shifts[:8]=1
    report=dict(format='cryptoqubo.dyadic-terminal-fold-polish.v1',status='sat',
        source=source.as_posix(),variables=34,auxiliary_bits=0,public_catalog_mutated=False,
        trace=[],initial_score=score(global_coefficients(best)),
        global_coefficient_optimality_proved=False,uniform_linear_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('terminal_fold_cell_polish',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
            model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=5
            coef=model.addMVar(211,lb=-gp.GRB.INFINITY);maximum=model.addVar(lb=2)
            model.addMConstr(zero.astype(float),coef,gp.GRB.EQUAL,np.zeros(len(zero)))
            model.addMConstr(rows.astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(len(rows)))
            model.addConstr(coef+shifts<=maximum);model.addConstr(coef+shifts>=-maximum)
            model.setObjective(maximum)
            for iteration in range(80):
                if time.monotonic()>=deadline:break
                model.Params.TimeLimit=min(5,max(.1,deadline-time.monotonic()))
                model.optimize()
                if not model.SolCount:break
                values=coef.X;bad,minimum,complete=violations(values,zeros,deadline)
                report['trace'].append(dict(iteration=iteration,status=int(model.Status),
                    maxQ_lower_bound=float(maximum.X),new_cuts=len(set(bad)-known),
                    minimum_invalid_energy=minimum,complete_separation=complete))
                if not complete:break
                if not bad:
                    report['whole_cube_continuous_maxQ']=float(maximum.X)
                    for candidate in common_denominator_candidates(values,zero,maximum=10000,denominator_limit=128):
                        if score(global_coefficients(candidate))>=score(global_coefficients(best)):continue
                        try:verify_cell(candidate)
                        except ValueError:continue
                        best=candidate;report['integer_recovery_stage']='common_denominator'
                        break
                    # Only integer coefficient variables: zero equations/cuts
                    # are unchanged, and the incumbent seeds the existing model.
                    for i,var in enumerate(coef.tolist()):var.VType=gp.GRB.INTEGER;var.Start=best[i]
                    maximum.Start=score(global_coefficients(best))[0]
                    model.Params.Method=-1;model.Params.TimeLimit=min(15,max(.1,deadline-time.monotonic()))
                    model.optimize()
                    if model.SolCount:
                        candidate=tuple(map(int,np.rint(coef.X)))
                        if not np.any(zero@np.asarray(candidate)):
                            bad,_,complete=violations(candidate,zeros,deadline)
                            if complete and not bad:
                                verify_cell(candidate)
                                if score(global_coefficients(candidate))<score(global_coefficients(best)):
                                    best=candidate;report['integer_recovery_stage']='integer_coefficients'
                            elif complete:
                                fresh=sorted(set(bad)-known);known.update(fresh)
                                _,add=features(np.asarray(fresh,dtype=np.uint64),20)
                                model.addMConstr(add.astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(len(add)))
                                continue
                    break
                fresh=sorted(set(bad)-known)
                if not fresh:break
                known.update(fresh);_,add=features(np.asarray(fresh,dtype=np.uint64),20)
                model.addMConstr(add.astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(len(add)))
    q=global_coefficients(best);updated=dict(record,cell_coefficients=best,coefficients=q,
        max_abs_coefficient=score(q)[0],nonzero_coefficients=score(q)[1],coefficient_l1=score(q)[2])
    # Domain-weight lineage belongs to the initial seed, not the polished QUBO.
    updated['construction']='whole functional-cell LP-first polishing with exact integer cube audit'
    for key in ('domain_penalty_weight','minimum_domain_weight','analytic_safe_domain_weight',
                'critical_domain_weight_witness','coefficient_line_proof'):
        updated.pop(key,None)
    fields=[2*v for v in q[:34]]
    import itertools
    for (i,j),v in zip(itertools.combinations(range(34),2),q[34:-1]):fields[i]+=v;fields[j]+=v
    updated.update(max_h=max(map(abs,fields))/4,max_J=max(map(abs,q[34:-1]))/4,
        interaction_edges=sum(v!=0 for v in q[34:-1]),independent_cell_audit=verify_cell(best))
    report.update(best_certificate=updated,final_score=score(q),seconds=time.monotonic()-begin,
                  exact_integer_verified=True)
    atomic_json(output,report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=100);args=parser.parse_args()
    r=polish(args.source,args.output,args.seconds)
    print(dict(status=r['status'],initial_score=r['initial_score'],final_score=r['final_score'],seconds=r['seconds']))
