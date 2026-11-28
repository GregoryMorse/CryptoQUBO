"""Trim a known-feasible collective precision cell, AFTER feasibility.

Dense matrices are limited to the8192-word thirteen-port cell, not the
entire multiplication leaf. Exact integer verification gates every point.
The integer phase starts from the best verified LP-derived incumbent.
"""
from pathlib import Path
import argparse
import copy
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_ternary_precision_cell import conditional_table,parent_coefficients
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics
from sat_qubo.ternary_unit_chart import _unit729_precision21_unverified_record,_embed_quadratic


def tables(cell):
    bits,F=features(range(8192),13)
    _conditional,_,valid,words=conditional_table(cell)
    full_valid=np.zeros(8192,dtype=bool);full_valid[words[valid]]=True
    required=words[cell['required_conditional_rows']].astype(np.int64)
    return bits,F,full_valid,required


def validate(cell,q):
    _bits,F,valid,required=tables(cell);q=tuple(map(int,q))
    E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if np.any(E<0)or np.any(E[~valid]<1)or np.any(E[required]):
        raise ValueError('polished precision cell failed complete exact integer cube')
    result=copy.deepcopy(cell)
    if tuple(result['coefficients'])!=q:
        for name in('conditional_coefficients','parent_penalty_weight'):
            if name in result:result['source_'+name]=result.pop(name)
        result['old_parent_penalty_energy_decomposition_NOT_claimed']=True
    m=metrics(dict(variables=13,coefficients=q,left_weights=[1]*13,right_weights=[1]*13))
    result.update(coefficients=q,all_zero_words=np.flatnonzero(E==0).tolist(),
        full_cube_assignments_checked=8192,maxQ=m['maxQ'],nnz=m['nnz'],L1=m['L1'],
        maxh=m['maxh'],maxJ=m['maxJ'],quadratic_terms=m['quadratic_terms'])
    return result


def run(source,output,seconds=12,zero_fields=False,context729=False):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable precision-cell polish required')
    report=json.loads(source.read_bytes());cell=report['candidate']
    if cell is None:raise ValueError('known feasible collective precision cell required')
    began=time.monotonic();cell=validate(cell,cell['coefficients']);best=cell
    _bits,F,valid,required=tables(cell);trace=[]
    if zero_fields:
        old=cell['coefficients'];other=restrict_coefficients(old,[(i,1,-1)for i in range(13)],13)
        q=tuple(a+b for a,b in zip(old,other));divisor=math.gcd(*q)or 1
        best=validate(cell,tuple(v//divisor for v in q))
        if best['maxh']!=0:raise ValueError('complement symmetrization did not eliminate Ising fields')
    if context729 and not zero_fields:raise ValueError('the contextual coupler bound requires zero Ising fields')
    def rank(c):
        if not context729:return c['maxQ'],c['nnz'],c['L1']
        m=metrics(_unit729_precision21_unverified_record(c))
        return 4*m['maxJ'],m['quadratic_terms'],m['L1']
    if context729:
        ports=(0,1,2,3,4,5,6,11,12,13,14,19,20)
        columns=[]
        for i in range(92):
            basis=[0]*92;basis[i]=1;columns.append(_embed_quadratic(basis,ports,21))
        embedding=np.asarray(columns,dtype=float).T
        empty=dict(cell,coefficients=[0]*92)
        fixed=np.asarray(_unit729_precision21_unverified_record(empty)['coefficients'],dtype=float)
        context_matrix=embedding[21:-1];context_constant=fixed[21:-1]
    def consider(values):
        nonlocal best
        try:candidate=validate(cell,values)
        except ValueError:return
        if zero_fields and candidate['maxh']!=0:return
        if rank(candidate)<rank(best):best=candidate
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for integer in(False,True):
            remaining=seconds-(time.monotonic()-began)
            if remaining<.05:break
            with gp.Model('known_feasible_collective_precision_polish',env=env)as model:
                cap=int(rank(best)[0])if context729 else best['maxQ']
                model.Params.Threads=1;model.Params.SoftMemLimit=1
                model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
                model.Params.TimeLimit=min(2,remaining)if not integer else remaining
                if context729:
                    # Pair bounds plus h=0 bound every linear term, and an
                    # anchor zero bounds the constant. These finite bounds
                    # follow from the known feasible context cap.
                    pair_bound=cap+int(np.max(np.abs(context_constant)))
                    bounds=np.asarray([6*pair_bound]*13+[pair_bound]*78+[156*pair_bound],dtype=float)
                else:bounds=np.full(92,cap,dtype=float)
                q=model.addMVar(92,lb=-bounds,ub=bounds,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                T=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                if context729:
                    model.addConstr(context_matrix@q+context_constant<=T)
                    model.addConstr(context_matrix@q+context_constant>=-T)
                else:model.addConstr(q<=T);model.addConstr(q>=-T)
                model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
                model.addMConstr(F[required].astype(float),q,'=',np.zeros(len(required)))
                if zero_fields:
                    fields=np.zeros((13,92));fields[np.arange(13),np.arange(13)]=2;at=13
                    for i in range(13):
                        for j in range(i+1,13):fields[i,at]=fields[j,at]=1;at+=1
                    model.addMConstr(fields,q,'=',np.zeros(13))
                if integer:q.Start=np.asarray(best['coefficients']);T.Start=cap
                model.setObjective(T);model.optimize()
                row=dict(integer=integer,status=int(model.Status),solutions=int(model.SolCount),runtime=float(model.Runtime),incumbent_cap=cap)
                if model.SolCount:
                    row['objective']=float(T.X)
                    if integer:consider(tuple(map(int,np.rint(q.X))))
                    else:
                        for candidate in common_denominator_candidates(q.X,F[required],maximum=10**6,denominator_limit=256):
                            consider(candidate)
                            if rank(best)[0]<=math.ceil(float(T.X)-1e-7):break
                trace.append(row)
    atomic_json(output,dict(status='known_feasible_collective_precision_cell_polished',
        source=source.as_posix(),source_cell=cell,candidate=best,trace=trace,
        zero_Ising_fields_enforced=zero_fields,complete_cube_assignments_checked=8192,
        assembled_unit729_coupler_context_objective=context729,
        global_optimality_NOT_claimed=True,production_catalog_mutated=False,seconds=time.monotonic()-began))
    print('CELL POLISHED',cell['maxQ'],'->',best['maxQ'],'nnz',best['nnz'],'h',best.get('maxh'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=12)
    p.add_argument('--zero-fields',action='store_true');p.add_argument('--context729',action='store_true')
    a=p.parse_args();run(a.source,a.output,a.seconds,a.zero_fields,a.context729)
