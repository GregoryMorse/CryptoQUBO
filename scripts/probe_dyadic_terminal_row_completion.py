#!/usr/bin/env python3
"""Complete a terminal fold on a verified parent domain, then repair off-domain.

P is the sum of existing nonnegative majority penalties. Its zeros are
exactly the correct parent chart, with F free. Solve only E=0 on correct F
and E>=1 on flipped F, without coefficient bounds. For integer E, adding
K*P with K>=1-(constant+sum(negative coefficients)) repairs every incorrect
parent state: P>=1 there. No auxiliary is added. A finite streamed cube can
tighten K; coefficient-line optimization is exact but not globally optimal.
This is a fixed finite chart construction, not an all-width recurrence.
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
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.integer_qubo_rechart import optimal_integer_domain_weight
from scripts.probe_dyadic_terminal_majority_fold import GATES,source_table
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,features


def parent_domain():
    width=20;linear=[0]*width;pairs={}
    def add(i,j,v):
        key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+v
    for gate,inputs in enumerate(GATES[:11]):
        nodes=[i if i<11 else 8+i-11 for i in inputs];output=8+gate
        if any(i>=output for i in nodes):raise AssertionError('parent graph must be acyclic')
        linear[output]+=3
        for i,j in itertools.combinations(nodes,2):add(i,j,1)
        for i in nodes:add(i,output,-2)
    return tuple(_zero_auxiliary_vector(0,linear,pairs))


def parent_chart():
    raw,states,fold=source_table(8);bits=np.column_stack((raw,states[:,:11],fold))
    words=(bits@np.asarray([1<<i for i in range(20)])).astype(np.uint64)
    _,zero=features(words,20);_,flipped=features(words^(1<<19),20)
    domain=parent_domain()
    if np.any(zero@np.asarray(domain)) or np.any(flipped@np.asarray(domain)):
        raise AssertionError('parent energy failed on the declared domain')
    return words,zero,flipped,domain


def verify_domain_rows(bare,zero,flipped):
    return bool(len(bare)==211 and all(type(v) is int for v in bare) and max(map(abs,bare))<=10000
            and not np.any(zero@np.asarray(bare,dtype=np.int64))
            and np.all(flipped@np.asarray(bare,dtype=np.int64)>=1))


def embed_global(cell):
    width=34;nodes=(*range(8),*range(11,23));linear=[1]*11+[0]*12+[1]*11
    pairs={(i,23+i):-2 for i in range(11)}
    for i,v in zip(nodes,cell[:20]):linear[i]+=v
    for (i,j),v in zip(itertools.combinations(nodes,2),cell[20:-1]):
        pairs[i,j]=pairs.get((i,j),0)+v
    return tuple(_zero_auxiliary_vector(cell[-1],linear,pairs))


def tighten_and_compile(bare,domain,zero_words):
    minimum=0;critical=None;inside_words=[];inside_min=None;analytic=max(0,1-bare[-1]-sum(v for v in bare[:-1] if v<0))
    for start in range(0,1<<20,16384):
        words=np.arange(start,min(start+16384,1<<20),dtype=np.uint64)
        _,matrix=features(words,20)
        energy=matrix@np.asarray(bare,dtype=np.int64);parent=matrix@np.asarray(domain,dtype=np.int64)
        if np.any(parent<0):raise AssertionError('parent polynomial is negative')
        inside=parent==0
        inside_words.extend(map(int,words[inside]))
        if np.any(energy[inside]<0):raise AssertionError('inside-parent row proof failed')
        if inside.any():inside_min=int(energy[inside].min()) if inside_min is None else min(inside_min,int(energy[inside].min()))
        outside=np.flatnonzero(~inside)
        if len(outside):
            needs=(parent[outside]-energy[outside])//parent[outside]
            j=int(np.argmax(needs));need=int(needs[j])
            if need>minimum:
                minimum=need;at=int(outside[j]);critical=dict(word=int(words[at]),bare_energy=int(energy[at]),parent_energy=int(parent[at]))
    expected=sorted([*map(int,zero_words),*(int(w)^(1<<19) for w in zero_words)])
    if inside_words!=expected:raise AssertionError('parent zero chart has unexpected assignments')
    if minimum>analytic:raise AssertionError('exact domain weight exceeds proven safe bound')
    global_bare=embed_global(bare)
    # embed_global includes COPY. A penalty D must not include those copies a
    # second time; subtract the embedding of the zero polynomial exactly.
    copies=embed_global((0,)*211)
    global_domain=tuple(a-b for a,b in zip(embed_global(domain),copies))
    q,weight,line=optimal_integer_domain_weight(global_bare,global_domain,minimum)
    cell=tuple(a+weight*b for a,b in zip(bare,domain))
    zero_set=set(map(int,zero_words));actual=[];invalid_min=None
    for start in range(0,1<<20,16384):
        words=np.arange(start,min(start+16384,1<<20),dtype=np.uint64);_,matrix=features(words,20)
        energy=matrix@np.asarray(cell,dtype=np.int64)
        valid=np.asarray([int(w) in zero_set for w in words],dtype=bool)
        if np.any(energy[valid]) or np.any(energy[~valid]<1):raise AssertionError('complete repaired cell audit failed')
        actual.extend(map(int,words[energy==0]))
        invalid=int(energy[~valid].min());invalid_min=invalid if invalid_min is None else min(invalid_min,invalid)
    if actual!=sorted(zero_set):raise AssertionError('repaired cell zero chart changed')
    raw,states,fold=source_table();source=np.column_stack((raw,states[:,:11],fold,raw))
    full_words=source@np.asarray([1<<i for i in range(34)],dtype=np.int64)
    _,matrix=features(full_words.astype(np.uint64),34)
    if np.any(matrix@np.asarray(q,dtype=np.int64)):raise AssertionError('global copy assembly lost a source zero')
    left=(2730,3276,3640,240,992,4032,3968,3840,3584,3072,2048,
          2496,384,256,1536,3072,3328,1024,2560,1024,2048,2048,2048)
    right=tuple(1<<(i+1) for i in range(11))
    x=(1+source[:,:23]@np.asarray(left))%4096;y=(1+source[:,23:]@np.asarray(right))%4096
    if np.any(x*y%4096!=1) or len(set(zip(map(int,x),map(int,y))))!=2048:
        raise AssertionError('folded global decoder lost unit inverse coverage')
    fields=[2*v for v in q[:34]]
    for (i,j),v in zip(itertools.combinations(range(34),2),q[34:-1]):fields[i]+=v;fields[j]+=v
    return dict(status='sat',mode='product',modulus=4096,target=1,variables=34,existing_variables=34,auxiliary_bits=0,
        left_offset=1,right_offset=1,left_basis=left,right_basis=right,coefficients=q,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        max_h=max(map(abs,fields))/4,max_J=max(map(abs,q[34:-1]))/4,
        interaction_edges=sum(v!=0 for v in q[34:-1]),expected_raw_zero_words=sorted(map(int,full_words)),
        semantic_unit_pairs=2048,cell_coefficients=cell,bare_cell_coefficients=bare,parent_cell_coefficients=domain,
        domain_penalty_weight=weight,minimum_domain_weight=minimum,analytic_safe_domain_weight=analytic,
        critical_domain_weight_witness=critical,coefficient_line_proof=line,
        verification=dict(exact_integer_cell_assignments=1<<20,cell_zero_words=actual,cell_invalid_gap=invalid_min,
            parent_domain_zero_assignments=512,global_unit_witnesses_verified=2048,
            physical_cube_assignments_proved=1<<34,proof='Nonnegative complete20-bit cell plus eleven nonnegative copy equalities',
            global_full_cube_materialized=False),uniform_linear_recurrence_proved=False,
        global_variable_minimality_proved=False,global_coefficient_optimality_proved=False)


def probe(output,seconds=75):
    import gurobipy as gp
    began=time.monotonic();words,zero,flipped,domain=parent_chart()
    report=dict(format='cryptoqubo.dyadic-terminal-functional-row-completion.v1',status='running',
        variables=34,LP_rows=512,LP_coefficients=211,public_catalog_mutated=False,
        scope='Exact functional parent chart with existing nonnegative majority encoding; not all radices',
        artificial_coefficient_box=False,uniform_linear_recurrence_proved=False)
    best=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('terminal_row_completion',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
            model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=min(10,seconds)
            coef=model.addMVar(211,lb=-gp.GRB.INFINITY)
            model.addMConstr(zero.astype(float),coef,gp.GRB.EQUAL,np.zeros(256))
            model.addMConstr(flipped.astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(256))
            model.setObjective(0);model.optimize();report['feasibility_numeric_status']=int(model.Status)
            for stage in ('feasibility','LP_bare_maxQ'):
                if not model.SolCount:break
                for candidate in common_denominator_candidates(coef.X,zero,denominator_limit=256,maximum=10000):
                    if verify_domain_rows(candidate,zero,flipped) and (best is None or max(map(abs,candidate))<max(map(abs,best))):best=candidate
                if stage=='feasibility':
                    maximum=model.addVar(lb=0);model.addConstr(coef<=maximum);model.addConstr(coef>=-maximum)
                    model.setObjective(maximum);model.Params.TimeLimit=min(10,max(.1,seconds-(time.monotonic()-began)))
                    model.optimize();report['norm_numeric_status']=int(model.Status)
                else:break
    if best is not None:
        report['best_certificate']=tighten_and_compile(best,domain,words)
        report['status']='sat'
    else:report['status']='unknown'
    report['seconds']=time.monotonic()-began;atomic_json(output,report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path);parser.add_argument('--seconds',type=float,default=75)
    args=parser.parse_args();r=probe(args.output,args.seconds)
    print(dict(status=r['status'],seconds=r['seconds'],score=[r.get('best_certificate',{}).get(k)
        for k in ('variables','max_abs_coefficient','nonzero_coefficients')]))
