#!/usr/bin/env python3
"""Polish an already verified small shared leaf against DECODED semantics.

Keep the complete old zero chart, allowing additional valid zeros. Controllers
with no energy terms stay uncoupled. Their assignments are universally
projected: a core word needs energy>=1 if ANY controller setting is invalid.
This projection is equivalent to full-cube inequalities for this architecture,
not an internal prefix-cell truth-table restriction. Integer/full-cube checks
gate every accepted point; numerical bounds are not exact lower certificates.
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
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json


def projected_geometry(leaf):
    audit=verify_shared_leaf(leaf);n=leaf['variables']
    if n>20:raise ValueError('small physical core only')
    _c,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n)
    active=sorted({i for i,v in enumerate(linear) if v}|{i for pair,v in pairs.items() if v for i in pair})
    if not 1<=len(active)<=14:raise ValueError('nonempty core limited to14 bits')
    full_words=np.arange(1<<n,dtype=np.uint64)
    full_bits=((full_words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    projected=full_bits[:,active]@np.asarray([1<<i for i in range(len(active))])
    m=leaf['modulus'];x=(leaf['left_offset']+full_bits@np.asarray(leaf['left_weights']))%m
    y=(leaf['right_offset']+full_bits@np.asarray(leaf['right_weights']))%m
    invalid=(x*y%m!=1).astype(np.int8)
    threshold=np.zeros(1<<len(active),dtype=np.int8)
    np.maximum.at(threshold,projected,invalid)
    zeros=np.unique(projected[np.asarray(audit['all_zero_words'],dtype=np.int64)])
    mapping={old:new for new,old in enumerate(active)}
    aliases=tuple((mapping[i],0,1) if i in mapping else (None,0,0) for i in range(n))
    q=restrict_coefficients(leaf['coefficients'],aliases,len(active))
    _,matrix=features(np.arange(1<<len(active)),len(active))
    if matrix.size*8>16*(1<<20):raise ValueError('projected full feature matrix exceeds16MiB')
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<threshold) or np.any(energy[zeros]):raise AssertionError('known feasible source failed universal projection')
    return dict(active=active,matrix=matrix,threshold=threshold,zeros=zeros,coefficients=q,
        projection=projected,full_invalid=invalid,source_verification=audit)


def embed_core(leaf,active,q):
    c,linear,pairs=_zero_auxiliary_terms(q,len(active));full=[0]*leaf['variables']
    for i,v in enumerate(linear):full[active[i]]=int(v)
    updated=dict(leaf);updated['coefficients']=tuple(_zero_auxiliary_vector(int(c),full,
        {(active[i],active[j]):int(v) for (i,j),v in pairs.items()}))
    updated['verification']=verify_shared_leaf(updated);updated['metrics']=metrics(updated)
    return updated


def score(q):return max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q))


def run(source,output,seconds=55):
    import gurobipy as gp
    if not 1<=seconds<=90:raise ValueError('bounded single-core polish required')
    leaf=json.loads(Path(source).read_text());g=projected_geometry(leaf)
    matrix=g['matrix'];zeros=g['zeros'];best=tuple(g['coefficients']);initial=score(best)
    started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.shared-semantic-core-polish.v1',status='verified_source_only',
        modulus=leaf['modulus'],physical_variables=leaf['variables'],core_variables=len(g['active']),
        source=str(source),source_score=initial,stages=[],public_catalog_mutated=False,
        complete_original_zero_chart_retained=True,additional_valid_zeros_allowed=True,
        projection='universal over all energy-free controller settings',
        uniform_linear_recurrence_proved=False,global_coefficient_optimality_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for name,limit in [('LP_maxQ',5),('integer_maxQ',25),('integer_nnz',15),('integer_L1',15)]:
            remaining=deadline-time.monotonic()
            if remaining<.2:break
            cap=score(best)[0];stage=dict(name=name)
            with gp.Model('shared_decoded_inverse_'+name,env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.TimeLimit=min(limit,remaining);model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                integer=name!='LP_maxQ';q=model.addMVar(len(best),lb=-cap,ub=cap,
                    vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                q.Start=np.asarray(best,dtype=float)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,g['threshold'].astype(float))
                model.addMConstr(matrix[zeros].astype(float),q,gp.GRB.EQUAL,np.zeros(len(zeros)))
                if name.endswith('maxQ'):
                    radius=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                    model.addConstr(q<=radius);model.addConstr(q>=-radius);radius.Start=cap;model.setObjective(radius)
                else:
                    nz=model.addMVar(len(best),vtype=gp.GRB.BINARY)
                    model.addConstr(q<=cap*nz);model.addConstr(q>=-cap*nz);nz.Start=(np.asarray(best)!=0).astype(float)
                    if name=='integer_nnz':model.setObjective(nz.sum())
                    else:
                        model.addConstr(nz.sum()<=score(best)[1]);absolute=model.addMVar(len(best),lb=0,ub=cap)
                        model.addConstr(absolute>=q);model.addConstr(absolute>=-q)
                        absolute.Start=np.abs(np.asarray(best));model.setObjective(absolute.sum())
                model.optimize();stage.update(numeric_status=int(model.Status),solutions=int(model.SolCount))
                if model.SolCount:
                    values=q.X
                    stage['numeric_objective']=float(model.ObjVal)
                    if integer:
                        try:stage['numeric_bound']=float(model.ObjBound)
                        except (AttributeError,gp.GurobiError):pass
                    candidates=[tuple(map(int,np.rint(values)))] if integer else common_denominator_candidates(values,matrix[zeros],maximum=10000,denominator_limit=128)
                    for candidate in candidates:
                        energy=matrix@np.asarray(candidate,dtype=np.int64)
                        if np.any(energy<g['threshold']) or np.any(energy[zeros]):continue
                        if score(candidate)<score(best):
                            point=embed_core(leaf,g['active'],candidate)
                            best=candidate;stage['independently_verified_improvement']=score(best)
                    stage['fixed_zero_chart_optimality_solver_reported']=bool(model.Status==gp.GRB.OPTIMAL and integer)
                report['stages'].append(stage)
    final=embed_core(leaf,g['active'],best)
    old_zero_words=set(g['source_verification']['all_zero_words'])
    new_zero_words=set(final['verification']['all_zero_words'])
    if not old_zero_words<=new_zero_words:raise AssertionError('polish lost an original complete unit witness')
    if 'cell_verification' in final:final['source_cell_verification']=final.pop('cell_verification')
    if 'cell_coefficients' in final:final['source_cell_coefficients']=final['cell_coefficients']
    final.update(cell_coefficients=best,cell_active_physical_ports=g['active'],
        cell_interface='universally_projected_decoded_inverse_relation_not_internal_prefix',
        original_zero_chart_preserved=True,additional_valid_zeros_may_exist=True,
        coefficient_polish_scope='fixed old zeros and uncoupled controllers; all decoded inverse semantics',
        global_minimality_proved=False)
    report.update(status='verified_improvement' if score(best)<initial else 'verified_source_only',
        best_score=score(best),best_certificate=final,seconds=time.monotonic()-started,
        full_physical_cube_assignments_verified=1<<leaf['variables'],
        source_zero_words=len(old_zero_words),final_zero_words=len(new_zero_words),
        additional_semantically_valid_zero_words=len(new_zero_words-old_zero_words),
        independent_exact_lower_bound_certificate_exported=False)
    atomic_json(output,report)
    print(dict(status=report['status'],modulus=leaf['modulus'],baseline=initial,best=score(best),metrics=final['metrics'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=55)
    a=p.parse_args();run(a.source,a.output,a.seconds)
