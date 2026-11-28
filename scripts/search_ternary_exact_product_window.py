#!/usr/bin/env python3
"""Resynthesize a coupled signed-trit product, reusing majority coordinates.

The two new physical outputs are a balanced-trit code p+q-1. Thus an exact
integer decoder works at every precision, rather than only modulo three.
Canonical input codes are optional. Pure LP feasibility is tried before an
ANY-alias joint model; only complete integer-cube certificates are accepted.
This is a finite window search, not an arbitrary-width recurrence theorem.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates


def relation_table(known='squares',canonical=True,zero_code=None):
    triples={'none':(), 'one_square':((0,1,2),),
             'squares':((0,1,2),(0,3,4)),
             'cross_control':((0,1,3),(0,1,4))}[known]
    n=7+len(triples);words=np.arange(1<<n,dtype=np.int64)
    bits=(words[:,None]>>np.arange(n))&1;a,b,c,d,e=bits[:,:5].T
    target=(1-2*a)*(b+c-1)*(d+e-1)
    valid=np.ones(len(words),dtype=bool)
    if canonical:valid&=(b<=c)&(d<=e)
    for output,nodes in enumerate(triples,5):
        valid&=bits[:,output]==(bits[:,nodes].sum(axis=1)>=2)
    valid&=bits[:,-2]+bits[:,-1]-1==target
    if zero_code is not None:
        valid&=(target!=0)|(bits[:,-2]==zero_code)
    groups=defaultdict(list)
    for w in np.flatnonzero(valid):
        groups[int(a[w]),int(b[w]+c[w]-1),int(d[w]+e[w]-1)].append(int(w))
    if len(groups)!=18:raise AssertionError('signed product window lost a semantic trit fiber')
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(words),dtype=np.int64)))
    return bits,matrix,valid,[groups[key] for key in sorted(groups)],triples


def verify(q,known='squares',canonical=True,zero_code=None):
    bits,matrix,valid,groups,triples=relation_table(known,canonical,zero_code)
    if len(q)!=matrix.shape[1] or any(type(v) is not int for v in q):return None
    if max(map(abs,q))>10**7:return None
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1):return None
    if any(np.min(energy[group])!=0 for group in groups):return None
    return dict(status='sat',variables=bits.shape[1],raw_input_variables=5,
        existing_majority_ports=len(triples),new_exposed_ports=2,hidden_auxiliaries=0,
        known_majority_triples=triples,canonical_input_codes=canonical,zero_output_code=zero_code,
        coefficients=q,decoder_coefficients=(-1,*([0]*(bits.shape[1]-2)),1,1),
        decoder_exact_integer=True,max_abs_coefficient=max(map(abs,q)),
        nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        verification=dict(assignments=len(bits),semantic_trit_groups=18,
            raw_zero_words=np.flatnonzero(energy==0).tolist(),minimum_invalid_energy=int(energy[~valid].min()),
            exact_integer_cube_verified=True,shared_thermometer_aliases_are_compatible=canonical,
            any_output_alias_semantics=True),uniform_recurrence_proved=False)


def recover(values,matrix,valid,groups,known,canonical,zero_code):
    energies=matrix@values
    if np.any(energies<np.where(valid,0.,1.)-1e-6):return None
    if any(abs(float(energies[group].min()))>1e-6 for group in groups):return None
    chosen=[group[np.argmin(energies[group])] for group in groups]
    for q in common_denominator_candidates(values,matrix[chosen],denominator_limit=1024,maximum=10**6):
        result=verify(tuple(map(int,q)),known,canonical,zero_code)
        if result is not None:return result
    return None


def search(known='squares',canonical=True,seconds=45):
    import gurobipy as gp
    if not 0<seconds<=120:raise ValueError('finite single-thread budget required')
    started=time.monotonic();report=dict(format='cryptoqubo.ternary-exact-product-window.v1',
        status='unknown',known=known,canonical_input_codes=canonical,trials=[],certificates=[],
        scope='Exact integer signed product in two balanced-trit outputs, specified reused majority ports, ANY semantic aliases',
        maxQ_restriction_before_feasibility=False,uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for zero_code in (None,0,1):
            bits,matrix,valid,groups,_triples=relation_table(known,canonical,zero_code)
            with gp.Model('signed_product_window_lp',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=2
                q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize()
                trial=dict(zero_output_code=zero_code,valid_aliases=int(valid.sum()),lp_status=int(model.Status))
                cert=recover(q.X,matrix,valid,groups,known,canonical,zero_code) if model.SolCount else None
            report['trials'].append(trial)
            if cert is not None:
                report.update(status='sat',certificates=[cert],seconds=time.monotonic()-started);return report
        # Internal selectors choose representatives. They are NOT QUBO ports.
        bits,matrix,valid,groups,_triples=relation_table(known,canonical)
        with gp.Model('signed_product_window_any_alias_feasibility',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=2
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started)-1)
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.NumericFocus=2;model.Params.IntegralityFocus=1
            q=model.addMVar(matrix.shape[1],lb=-1000,ub=1000)
            model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
            for i,group in enumerate(groups):
                choice=model.addVars(len(group),vtype=gp.GRB.BINARY,name=f'w{i}')
                model.addConstr(gp.quicksum(choice.values())==1)
                for j,w in enumerate(group):model.addGenConstrIndicator(choice[j],True,matrix[w].astype(float)@q==0)
            model.setObjective(0);model.optimize();report['joint_status']=int(model.Status)
            cert=recover(q.X,matrix,valid,groups,known,canonical,None) if model.SolCount else None
        if cert is not None:report.update(status='sat',certificates=[cert])
        else:report['status']='finished_without_verified_cell_not_cap_free_UNSAT'
    report['seconds']=time.monotonic()-started;return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--known',choices=('none','one_square','squares','cross_control'),default='squares')
    p.add_argument('--all-raw-codes',action='store_true');p.add_argument('--seconds',type=float,default=45)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    r=search(a.known,not a.all_raw_codes,a.seconds);atomic_json(a.output,r)
    print({k:r[k] for k in ('known','status','seconds')})
