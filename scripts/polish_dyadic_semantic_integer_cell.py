#!/usr/bin/env python3
"""LP-first integer norm polish allowing all semantically valid extra zeros.

Keep the256verified source zeros, but do NOT force other valid residue
representations to have positive energy. All invalid assignments retain an
integer gap>=1. This differs from strict fixed-chart polishing. The entire
20bit local and23bit physical cubes must pass before an improvement is saved.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_free_parent_semantic_cell import (
    dyadic_case,LazyCone,selected_words,energy_grid,exact_audit,embed_released,
)
from scripts.polish_streaming_fixed_leaf import features,score,atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import global_coefficients


def assembled_shifts():
    result=np.zeros(211,dtype=np.int64)
    result[:8]=1
    return result


def worst_invalid_words(case,values,limit=256):
    energy=energy_grid(case,np.asarray(values))
    deficit=case['threshold']-energy
    rows,states=np.nonzero(deficit>1e-7)
    if not len(rows):return np.asarray([],dtype=np.uint64)
    levels=deficit[rows,states]
    if len(rows)>limit:
        selected=np.argpartition(levels,-limit)[-limit:]
        rows=rows[selected];states=states[selected]
    return (rows+(states<<case['p'])).astype(np.uint64)


def run(output,seconds=75,seed=0):
    import gurobipy as gp
    case=dyadic_case('original');case.update(soft_memory_gib=2,lp_time_slice=2)
    source=tuple(case['known_coefficients']);audit=exact_audit(case,source)
    baseline=score(global_coefficients(source));best=source;best_score=baseline
    started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.dyadic-semantic-integer-polish.v1',status='verified_source_only',
        seed=seed,physical_variables=23,legacy_disjoint_variables=36,auxiliary_bits=0,
        LPs=0,full_cube_oracles=0,separated_rows=0,trace=[],source_score=baseline,
        preserves_selected_source_zeros=True,allows_additional_valid_semantic_zeros=True,
        public_catalog_mutated=False,uniform_linear_family_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        cone=LazyCone(case,env,report)
        try:
            words=selected_words(case,case['initial']);_,zeros=features(words,20)
            cone.add(words)
            cone.add(np.random.default_rng(seed).choice(1<<20,size=4096,replace=False))
            model=cone.model;q=cone.q
            radius=model.addVar(lb=2,ub=baseline[0])
            shifts=assembled_shifts()
            model.addConstr(q+shifts<=radius);model.addConstr(q+shifts>=-radius)
            model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(256))
            model.setObjective(radius)
            point=cone.optimize_closed(min(deadline,started+seconds*.35))
            if point is not None:
                report['full_semantic_continuous_radius']=float(radius.X)
            # A complete integer source is a valid warm start throughout.
            for i,var in enumerate(q.tolist()):var.VType=gp.GRB.INTEGER;var.Start=source[i]
            radius.VType=gp.GRB.INTEGER;radius.Start=baseline[0]
            model.Params.Method=-1;model.Params.Seed=seed;model.Params.MIPFocus=1
            iteration=0
            while time.monotonic()<deadline and not report.get('resource_stop'):
                model.Params.TimeLimit=max(.1,deadline-time.monotonic())
                model.optimize()
                step=dict(iteration=iteration,numeric_status=int(model.Status),solutions=int(model.SolCount),
                    active_rows=int(cone.seen.sum()))
                if not model.SolCount:
                    report['trace'].append(step);break
                values=q.X;bad=worst_invalid_words(case,values);report['full_cube_oracles']+=1
                step.update(radius=float(radius.X),new_violations=len(bad))
                if len(bad):
                    cone.add(bad);report['trace'].append(step);iteration+=1;continue
                candidate=tuple(map(int,np.rint(values)))
                if np.max(np.abs(values-np.asarray(candidate)))>1e-5 or np.any(zeros@np.asarray(candidate)):
                    step['integer_recovery_unknown']=True;report['trace'].append(step);break
                candidate_audit=exact_audit(case,candidate)
                candidate_score=score(global_coefficients(candidate));step['integer_score']=candidate_score
                if candidate_score<best_score:
                    best,best_score,audit=candidate,candidate_score,candidate_audit
                report['trace'].append(step)
                report['fixed_source_zero_chart_integer_norm_optimal']=model.Status==gp.GRB.OPTIMAL
                # This is a full-cube incumbent, even after a timeout. Do not
                # call a timed-out bound optimal or restart the same tree.
                break
        finally:model_memory=float(cone.model.MaxMemUsed);cone.model.dispose()
    report.update(cell_coefficients=best,cell_audit=audit,best_score=best_score,
        improved=best_score<baseline,solver_max_memory_gib=model_memory,seconds=time.monotonic()-started)
    report['integer_norm_optimality_is_solver_reported']=True
    report['independent_exact_lower_bound_certificate_exported']=False
    if report['improved']:
        leaf=embed_released(case,best,audit)
        report.update(status='verified_improvement',best_certificate=leaf)
    atomic_json(output,report)
    print(dict(status=report['status'],baseline=baseline,best=best_score,
        continuous_radius=report.get('full_semantic_continuous_radius'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=75)
    p.add_argument('--seed',type=int,default=0);a=p.parse_args();run(a.output,a.seconds,a.seed)
