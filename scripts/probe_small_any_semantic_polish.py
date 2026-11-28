#!/usr/bin/env python3
"""Small exact-integer coefficient search with FREE semantic representatives.

Unlike frozen-chart polishing, EVERY mathematically valid raw word is eligible
to supply a zero for its semantic group. No old zero equation is imposed.
This deliberately permits a full matrix ONLY at <=12 bits (<=4096 rows).
An incumbent proves entry feasibility. Timeout is UNKNOWN, and even numerical
model infeasibility is not filed as an exact arithmetic UNSAT certificate.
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
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,features,side_residues,score
from scripts.promote_streaming_leaf import verified_streaming_entry


def probe(modulus,output,*,cap,timeout=45,zero_fields=False,cache=DEFAULT_MODULAR_CACHE):
    import gurobipy as gp
    began=time.monotonic();entry=load_modular_cache(cache)[modulus,1,False]
    n=len(entry[2])+len(entry[3]);nl=len(entry[2])
    if n>12 or entry[7] or not 1<=cap<=10000 or not 1<=timeout<=90:
        raise ValueError('small zero-auxiliary width/cap/time budget required')
    record=dict(status='sat',mode='product',modulus=modulus,target=1,auxiliary_bits=0,
                left_basis=entry[2],right_basis=entry[3],coefficients=entry[6])
    _,_,source_audit=verified_streaming_entry(record)
    words=np.arange(1<<n,dtype=np.uint64);bits,matrix=features(words,n)
    lv=side_residues(entry[2],modulus);rv=side_residues(entry[3],modulus)
    residues=lv[(words&((1<<nl)-1)).astype(int)]
    valid=residues*rv[(words>>nl).astype(int)]%modulus==1
    valid_words=words[valid];groups=[np.flatnonzero(residues[valid]==r) for r in sorted(set(map(int,residues[valid])))]
    initial=np.asarray(entry[6],dtype=np.int64);initial_energy=matrix.astype(np.int64)@initial
    report=dict(format='cryptoqubo.chart-exchange-probe.v1',status='running',modulus=modulus,
        source_score=score(tuple(map(int,initial))),cap=cap,zero_field_restriction=zero_fields,
        source_verification=source_audit,semantic_groups=len(groups),eligible_raw_valid_words=len(valid_words),
        model_contains_all_raw_valid_representatives=True,old_zero_equalities_imposed=False,
        variables=n,auxiliary_bits=0,certificates=[],global_UNSAT_proved=False,
        global_coefficient_optimality_proved=False,uniform_width_recurrence_proved=False,
        full_matrix_budget=dict(maximum_width=12,actual_rows=len(words),int8_feature_bytes=matrix.nbytes),
        public_catalog_mutated=False)
    atomic_json(output,report)
    deadline=time.monotonic()+timeout
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env,gp.Model('small_ANY_semantics',env=env) as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=2.0
        model.Params.IntFeasTol=1e-9;model.Params.FeasibilityTol=1e-9
        model.Params.MIPFocus=1;model.Params.SolutionLimit=1
        q=model.addMVar(matrix.shape[1],lb=-cap,ub=cap,vtype=gp.GRB.INTEGER,name='q')
        choose=model.addMVar(len(valid_words),vtype=gp.GRB.BINARY,name='semantic_zero')
        model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
        # For each row, this is an exact bound on its energy from |q_i|<=cap.
        big_m=cap*matrix[valid].sum(axis=1,dtype=np.int64)
        model.addConstr(matrix[valid].astype(float)@q<=big_m*(1-choose))
        for group in groups:model.addConstr(choose[group].sum()>=1)
        if zero_fields:
            for i in range(n):
                pair_indices=[n+k for k,(a,b) in enumerate((a,b) for a in range(n) for b in range(a+1,n)) if i in (a,b)]
                model.addConstr(2*q[i]+q[pair_indices].sum()==0)
        if np.max(np.abs(initial),initial=0)<=cap:
            q.Start=initial;starts=np.zeros(len(valid_words))
            for group in groups:
                old_zeros=group[initial_energy[valid_words[group].astype(int)]==0]
                if not len(old_zeros):raise AssertionError('audited source lacks a group zero')
                starts[int(old_zeros[0])]=1
            choose.Start=starts
        model.setObjective(0.0)
        model.Params.TimeLimit=max(.01,deadline-time.monotonic()-1)
        model.optimize()
        report.update(solver_status=int(model.Status),branch_nodes=float(model.NodeCount),
                      seconds=time.monotonic()-began,status='unknown')
        if model.SolCount:
            values=tuple(map(int,np.rint(q.X)))
            if max(map(abs,values))>cap:
                raise AssertionError('rounded candidate violates the declared coefficient cap')
            if zero_fields:
                fields=[2*values[i] for i in range(n)];k=n
                for i in range(n):
                    for j in range(i+1,n):
                        fields[i]+=values[k];fields[j]+=values[k];k+=1
                if any(fields):raise AssertionError('rounded candidate violates exact zero fields')
            candidate=dict(record,coefficients=values,score=score(values))
            _,_,audit=verified_streaming_entry(candidate)
            candidate.update(verification=audit,exact_full_new_cube_audited=True,
                             current_certificate_proof='independent complete integer cube, freely selected semantic representatives',
                             expected_raw_zero_words=audit['all_zero_words'])
            report.update(status='sat',score=score(values),certificates=[candidate])
        elif model.Status==gp.GRB.INFEASIBLE:
            report['status']='bounded_model_numerically_infeasible'
        report['seconds']=time.monotonic()-began;atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('modulus',type=int);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--cap',type=int,required=True);parser.add_argument('--timeout',type=float,default=45)
    parser.add_argument('--zero-fields',action='store_true');parser.add_argument('--cache',type=Path,default=DEFAULT_MODULAR_CACHE)
    args=parser.parse_args();row=probe(args.modulus,args.output,cap=args.cap,timeout=args.timeout,zero_fields=args.zero_fields,cache=args.cache)
    print({key:row.get(key) for key in ('modulus','status','score','semantic_groups','eligible_raw_valid_words','seconds')})
