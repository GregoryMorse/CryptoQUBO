"""Known-feasible, LP-first exact ANY-zero polishing on small shared charts."""
from pathlib import Path
import argparse
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import direct_ternary81_alias_affine_unit_product_qubo,direct_power_three_affine_unit_product_qubo
from sat_qubo.shared_inverse_leaf import (
    quotient_affine_candidate,quotient_candidate,verify_shared_leaf,metrics,
    compile_shared_inverse_leaf,inverse_leaf_fingerprint)
from sat_qubo.modular_cache import load_modular_cache
from compiler.existential_literal_restriction import admissible_literals,restrict_literal
from compiler.partial_alias_gauges import best_capped_gauge
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json


def unit_fiber_groups(valid,decoded_left,modulus):
    """All unit inverse fibers, including multiples of3 at other primes."""
    return [np.flatnonzero(valid&(decoded_left==a)).tolist()
        for a in range(modulus)if math.gcd(a,modulus)==1]


def seed(kind):
    if kind=='circuit243':
        from sat_qubo.ternary_unit_chart import midpoint_unit243_leaf
        return midpoint_unit243_leaf()
    if kind=='retired9':
        leaf=compile_shared_inverse_leaf(81,coefficient_cap=2)
        if leaf['variables']!=10:raise ValueError('reviewed ten-coordinate Q2 parent required')
        choices=admissible_literals(leaf)
        if not choices:raise ValueError('polished semantic alias disappeared')
        return best_capped_gauge(restrict_literal(leaf,choices[0]),cap=64)['candidate']
    if kind.startswith('catalog'):
        return compile_shared_inverse_leaf(int(kind[len('catalog'):]))
    if kind.startswith('legacy'):
        modulus=int(kind[len('legacy'):])
        leaf=quotient_candidate(modulus,load_modular_cache()[modulus,1,False])
        if leaf['variables']>16:raise ValueError('dense ANY polish limited to16 native coordinates')
        verify_shared_leaf(leaf)
        return best_capped_gauge(leaf,cap=64)['candidate']or leaf
    p,e=direct_ternary81_alias_affine_unit_product_qubo()if kind=='compact10'else direct_power_three_affine_unit_product_qubo(4)
    r=dict(modulus=81,target=1,variables=p.n,auxiliary_bits=0,left_offset=p.left_offset,left_basis=p.left_basis,
        right_offset=p.right_offset,right_basis=p.right_basis,coefficients=e.coefficients,
        expected_raw_zero_words=sorted({sum(v<<i for i,v in enumerate(w))for _,w,_ in e.zero_witnesses}))
    leaf=quotient_affine_candidate(r)
    if kind=='retired11':
        choices=admissible_literals(leaf)
        if not choices:raise ValueError('known existential retirement disappeared')
        leaf=restrict_literal(leaf,choices[0])
    return best_capped_gauge(leaf,cap=64)['candidate']


def run(kind,output,seconds=18,zero_fields=False):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh small shared-chart polish required')
    began=time.monotonic();leaf=seed(kind);source_audit=verify_shared_leaf(leaf);n=leaf['variables'];m=leaf['modulus']
    if n>16:raise ValueError('dense ANY polish limited to16 native coordinates')
    if zero_fields and metrics(leaf)['maxh']!=0:raise ValueError('zero-field lane requires a known feasible zero-field seed')
    bits,F=features(range(1<<n),n)
    X=(leaf['left_offset']+bits.astype(np.int64)@np.asarray(leaf['left_weights']))%m
    Y=(leaf['right_offset']+bits.astype(np.int64)@np.asarray(leaf['right_weights']))%m
    valid=X*Y%m==1;rows=list(map(int,np.flatnonzero(valid)))
    groups=unit_fiber_groups(valid,X,m)
    old=tuple(leaf['coefficients']);best=leaf;cap=max(map(abs,old));oldE=F.astype(np.int64)@np.asarray(old,dtype=np.int64)
    care=[next(w for w in group if oldE[w]==0)for group in groups];trace=[]
    def save():
        atomic_json(output,dict(format='cryptoqubo.small-shared-ternary-polish.v1',kind=kind,
            status='known_feasible_small_chart_polish_finished',source_record=leaf,source_audit=source_audit,
            best_certificate=best,source_score=metrics(leaf),best_score=metrics(best),trace=trace,
            all_cube_rows_loaded=True,exact_ANY_indicators=True,production_catalog_mutated=False,
            zero_Ising_fields_enforced=zero_fields,
            global_optimality_NOT_claimed=True,seconds=time.monotonic()-began))
    def consider(point):
        nonlocal best
        candidate=dict(leaf,coefficients=list(map(int,point)))
        try:a=verify_shared_leaf(candidate)
        except ValueError:return
        candidate['verification']=a;candidate['metrics']=metrics(candidate)
        if tuple(candidate['coefficients'])!=tuple(old):
            if 'aliases'in candidate:candidate['decoder_source_aliases']=candidate.pop('aliases')
            if 'selected_complement_gauge_word'in candidate:
                candidate['decoder_source_complement_gauge_word']=candidate.pop('selected_complement_gauge_word')
            candidate.pop('cell_chart_is_before_complement',None)
            candidate.update(source_polynomial_restriction_claimed=False,
                coefficient_source_fingerprint=inverse_leaf_fingerprint(leaf))
        rank=lambda z:tuple(metrics(z)[k]for k in('maxQ','nnz','L1'))
        if rank(candidate)<rank(best):best=candidate
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for integer in(False,True):
            with gp.Model('small_shared_ternary_exact_care',env=env)as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.FeasibilityTol=1e-9
                model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
                q=model.addMVar(F.shape[1],lb=-cap,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                T=model.addVar(lb=0,ub=cap,vtype=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS)
                model.addConstr(q<=T);model.addConstr(q>=-T)
                if zero_fields:
                    fields=np.zeros((n,F.shape[1]));fields[np.arange(n),np.arange(n)]=2
                    column=n
                    for i in range(n):
                        for j in range(i+1,n):fields[i,column]=fields[j,column]=1;column+=1
                    model.addMConstr(fields,q,'=',np.zeros(n))
                model.addMConstr(F.astype(float),q,'>',(~valid).astype(float))
                if not integer:model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)))
                else:
                    # An exact integer point reconstructed from the LP is
                    # already a feasible incumbent. Do not restart the integer
                    # solve from the worse ORIGINAL source (e.g. Q5 after
                    # LP already produced Q3).
                    incumbent=np.asarray(best['coefficients'],dtype=np.int64)
                    incumbent_cap=metrics(best)['maxQ']
                    incumbent_energy=F.astype(np.int64)@incumbent
                    q.LB=-incumbent_cap;q.UB=incumbent_cap;T.UB=incumbent_cap
                    z=model.addMVar(len(rows),vtype=gp.GRB.BINARY);loc={w:i for i,w in enumerate(rows)}
                    qlist=q.tolist();zlist=z.tolist()
                    for w in rows:
                        expr=gp.LinExpr(F[w].astype(float).tolist(),qlist)
                        model.addGenConstrIndicator(zlist[loc[w]],True,expr,'=',0)
                    for group in groups:model.addConstr(z[[loc[w]for w in group]].sum()>=1)
                    q.Start=incumbent;T.Start=incumbent_cap
                    z.Start=np.asarray([int(incumbent_energy[w]==0)for w in rows])
                model.setObjective(T)
                remaining=seconds-(time.monotonic()-began)
                if remaining<.05:break
                model.Params.TimeLimit=min(2,remaining)if not integer else remaining;model.optimize()
                record=dict(integer=integer,status=int(model.Status),solutions=int(model.SolCount),runtime=float(model.Runtime))
                if integer:
                    record['warm_start_maxQ']=incumbent_cap
                    record['warm_start_uses_best_verified_point']=True
                if model.SolCount:
                    record['objective']=float(T.X)
                    if integer:
                        if np.max(np.abs(q.X-np.rint(q.X)))>1e-6:raise ValueError('noninteger solver point')
                        consider(tuple(map(int,np.rint(q.X))))
                    else:
                        for point in common_denominator_candidates(q.X,F[care],maximum=10000,denominator_limit=256):
                            if max(map(abs,point))<metrics(best)['maxQ']:consider(point)
                trace.append(record);save()
    save();print(kind,metrics(leaf),metrics(best),time.monotonic()-began,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kind',
        choices=('compact10','retired11','retired9','catalog81','catalog243','circuit243','legacy43','legacy53'),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=18)
    p.add_argument('--zero-fields',action='store_true')
    a=p.parse_args();run(a.kind,a.output,a.seconds,a.zero_fields)
