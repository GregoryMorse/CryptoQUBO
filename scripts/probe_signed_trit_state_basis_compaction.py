"""Compact the three known trit-product states by all Boolean basis changes.

Exhaust Boolean columns in span(1,a,b,c,d,e,h,i,C) exactly. Then try every
two-column readout of the exact product modulo the existing input span,
up to free output NOT/swap. Unbounded LP first; every positive integer
cell and every reported negative dual is whole-cube/rowwise verified.
"""
from pathlib import Path
from itertools import combinations
import argparse
import math
import sys
import time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import canonical_unit27_parent_leaf,signed_trit_product_states
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.probe_exact_signed_trit_two_state_cell import recover_farkas,verify_farkas


def basis_candidates():
    words=canonical_unit27_parent_leaf()['verification']['all_zero_words']
    raw=[[w>>i&1 for i in range(5)]for w in words]
    B=sp.Matrix([[1,*r,*signed_trit_product_states(r)]for r in raw])
    target=sp.Matrix([(2*a-1)*(c-b)*(d+e-1)for a,b,c,d,e in raw])
    pivots=B.T.rref()[1]
    if len(pivots)!=9:raise ValueError('reviewed known-state basis rank changed')
    inverse=B[list(pivots),:].inv();evaluation=B*inverse
    D=int(sp.ilcm(*[v.q for v in evaluation],*[v.q for v in inverse]))
    patterns=np.asarray([[(w>>i)&1 for i in range(9)]for w in range(512)],dtype=np.int64).T
    numerators=np.asarray(evaluation*D,dtype=np.int64)@patterns
    keep=np.all((numerators==0)|(numerators==D),axis=0)
    values=numerators[:,keep]//D;coefficients=np.asarray(inverse*D,dtype=np.int64)@patterns[:,keep]
    masks=[sum(int(v)<<k for k,v in enumerate(values[:,i]))for i in range(values.shape[1])]
    universe=(1<<18)-1;canonical=[i for i,mask in enumerate(masks)if mask<=mask^universe]
    candidates=[]
    for i,j in combinations(canonical,2):
        u=coefficients[6:,i];v=coefficients[6:,j];cross=np.cross(u,v)
        if not np.any(cross)or int(cross@np.asarray([-1,1,3])):continue
        C=B[:,:6].row_join(sp.Matrix(values[:,[i,j]]))
        decoder=C.gauss_jordan_solve(target)[0];den=int(sp.ilcm(*[x.q for x in decoder]))
        weights=[int(x*den)for x in decoder]
        if not weights[-1]or not weights[-2]:continue
        zero_words=[w+32*int(values[k,i])+64*int(values[k,j])for k,w in enumerate(words)]
        candidates.append(dict(output_truth_masks=(masks[i],masks[j]),decoder_numerator=weights,
            decoder_denominator=den,required_zero_words=zero_words))
    candidates.sort(key=lambda r:(r['decoder_denominator'],sum(map(abs,r['decoder_numerator'])),r['output_truth_masks']))
    return candidates,dict(input_words=words,known_state_basis_rank=9,
        all_Boolean_columns_in_known_state_span=values.shape[1],Boolean_columns_up_to_NOT=len(canonical),
        output_pairs_up_to_NOT_and_swap=len(candidates),basis_pivot_rows=pivots,
        basis_evaluation_denominator=D,complete_in_specified_basis=True,
        other_state_functions_outside_known_basis_NOT_excluded=True)


def table(candidate):
    bits,F=features(range(128),7);a,b,c,d,e,p,q=bits.T.astype(np.int64)
    domain=((a!=b)|(b!=c))&((a!=1-d)|((1-d)!=e))
    target=(2*a-1)*(c-b)*(d+e-1)
    decoder=np.asarray(candidate['decoder_numerator'],dtype=np.int64)
    valid=domain&(decoder[0]+bits.astype(np.int64)@decoder[1:]==candidate['decoder_denominator']*target)
    if not np.all(valid[candidate['required_zero_words']]):raise ValueError('exact candidate state readout failed')
    return bits,F,valid


def verify(candidate,coefficients):
    bits,F,valid=table(candidate);q=tuple(map(int,coefficients))
    E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if np.any(E<0)or np.any(E[~valid]<1)or np.any(E[candidate['required_zero_words']]):
        raise ValueError('whole seven-port cell failed exact replay')
    return dict(candidate,variables=7,hidden_coordinates=0,coefficients=q,
        all_zero_words=np.flatnonzero(E==0).tolist(),maxQ=max(map(abs,q)),
        nnz=sum(bool(v)for v in q),L1=sum(map(abs,q)),full_cube_assignments_checked=128,
        exact_integer_product_readout=True,all18_canonical_input_codes_covered=True)


def run(output,seconds=40):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable basis-compaction probe required')
    began=time.monotonic();candidates,enumeration=basis_candidates();records=[];best=None
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for index,candidate in enumerate(candidates):
            remaining=seconds-(time.monotonic()-began)
            if remaining<.05:break
            bits,F,valid=table(candidate);thresholds=(~valid).astype(np.int64)
            with gp.Model('known_basis_two_state_product',env=env)as model:
                model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
                model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                model.Params.TimeLimit=min(2,remaining)
                q=model.addMVar(29,lb=-gp.GRB.INFINITY)
                inequalities=model.addMConstr(F.astype(float),q,'>',thresholds.astype(float))
                selected=candidate['required_zero_words']
                equalities=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(18))
                model.setObjective(0);model.optimize();record=dict(index=index,candidate=candidate,status=int(model.Status))
                if model.SolCount:
                    for coefficients in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=1024):
                        try:best=verify(candidate,coefficients)
                        except ValueError:continue
                        break
                elif model.Status==gp.GRB.INFEASIBLE:
                    record['exact_farkas']=recover_farkas(inequalities.FarkasDual,equalities.FarkasDual,F,thresholds,selected)
                records.append(record)
                if best is not None:break
    all_exact=len(records)==len(candidates)and all(r.get('exact_farkas')for r in records)
    result=dict(status='verified_two_state_exact_product_cell'if best else('exactly_infeasible_in_known_Boolean_basis'if all_exact else'partial_known_basis_scan'),
        enumeration=enumeration,records=records,candidate=best,coefficient_cap_used=False,
        all_basis_pairs_exactly_decided=all_exact,global_two_state_infeasibility_NOT_claimed=True,
        production_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],len(records),enumeration['output_pairs_up_to_NOT_and_swap'],result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);a=p.parse_args();run(a.output,a.seconds)
