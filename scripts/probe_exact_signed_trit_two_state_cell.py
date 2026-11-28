"""Exhaust the 1024 ANY sections of the canonical signed-trit product code.

Five promised code inputs, two proposed output bits p,q, exact product p-q.
Every coefficient LP is unbounded; negative claims require integer Farkas
identities, not floating infeasibility statuses or a coefficient cap. This
does not exhaust other affine product readouts or other input code charts.
"""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
import argparse
import math
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from sat_qubo.ternary_unit_chart import canonical_unit27_parent_leaf


def relation_table():
    bits,F=features(range(128),7);valid=np.zeros(128,dtype=bool);groups=[]
    for raw in canonical_unit27_parent_leaf()['verification']['all_zero_words']:
        a,b,c,d,e=map(int,bits[raw,:5]);target=(2*a-1)*(c-b)*(d+e-1)
        group=[raw+32*p+64*q for p in(0,1)for q in(0,1)if p-q==target]
        valid[group]=True;groups.append(group)
    if len(groups)!=18 or sum(len(g)==2 for g in groups)!=10 or int(valid.sum())!=28:
        raise ValueError('canonical signed product section dimensions changed')
    return bits,F,valid,groups


def verify_cell(q):
    bits,F,valid,groups=relation_table()
    if len(q)!=29 or any(type(c)is not int for c in q):raise ValueError('exact seven-port quadratic required')
    if sum(map(abs,q))>=2**55:raise ValueError('bounded exact integer audit required')
    E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if np.any(E<0)or np.any(E[~valid]<1)or any(min(E[g])!=0 for g in groups):
        raise ValueError('two-state product cell failed full Boolean cube or ANY coverage')
    zeros=np.flatnonzero(E==0).tolist()
    for w in zeros:
        a,b,c,d,e,p,r=map(int,bits[w])
        if(2*a-1)*(c-b)*(d+e-1)!=p-r:raise ValueError('exact integer product readout failed')
    return dict(variables=7,input_ports=(0,1,2,3,4),output_state_ports=(5,6),
        hidden_coordinates=0,coefficients=q,product_offset=0,product_weights=(0,0,0,0,0,1,-1),
        maxQ=max(map(abs,q)),nnz=sum(bool(c)for c in q),L1=sum(map(abs,q)),
        all_zero_words=zeros,complete_cube_assignments_checked=128,
        all_18_canonical_input_codes_covered=True,decoder_is_exact_integer=True,
        uniform_recurrence_proved=False)


def verify_farkas(proof,F,thresholds,selected):
    total=[0]*F.shape[1];rhs=0
    for row,w in proof['inequality_weights']:
        if type(w)is not int or w<0 or not 0<=row<len(F):return False
        for j,c in enumerate(F[row]):total[j]+=w*int(c)
        rhs+=w*int(thresholds[row])
    for position,w in proof['equality_weights']:
        if type(w)is not int or not 0<=position<len(selected):return False
        for j,c in enumerate(F[selected[position]]):total[j]+=w*int(c)
    return not any(total)and rhs==proof['positive_rhs']and rhs>0


def recover_farkas(dual,zero_dual,F,thresholds,selected):
    values=-np.r_[dual,zero_dual]
    for bound in(64,1024,65536):
        ratios=[Fraction(float(v)).limit_denominator(bound)for v in values]
        scale=math.lcm(*(v.denominator for v in ratios))
        weights=[int(v*scale)for v in ratios];g=math.gcd(*weights)or 1
        weights=[v//g for v in weights]
        if max(map(abs,weights),default=0)>10**12:continue
        proof=dict(inequality_weights=[(i,w)for i,w in enumerate(weights[:len(F)])if w],
            equality_weights=[(i,w)for i,w in enumerate(weights[len(F):])if w],
            positive_rhs=sum(w*int(t)for w,t in zip(weights,thresholds)))
        if verify_farkas(proof,F,thresholds,selected):return proof
    return None


def parity_obstruction():
    """One exact contradiction covers every zero-product representative choice.

    Set b=1-c,d=e,q=1-p. Then the required zeros are the even parity
    words of (a,c,e,p). Quadratic moments of even/odd four-bit parity agree.
    The eight forced nonzero-product zeros occur in EVERY ANY section.
    """
    _bits,F,valid,groups=relation_table();good=[];bad=[]
    for word in range(16):
        a,c,e,p=(word>>i&1 for i in range(4))
        raw=a+2*(1-c)+4*c+8*e+16*e+32*p+64*(1-p)
        (good if(a+c+e+p)%2==0 else bad).append(raw)
    assert all(valid[w]for w in good)and all(not valid[w]for w in bad)
    assert all([w]in groups for w in good)
    proof=dict(inequality_weights=[(w,1)for w in bad],
        equality_weights=[(i,-1)for i in range(8)],positive_rhs=8)
    if not verify_farkas(proof,F,(~valid).astype(np.int64),good):
        raise ValueError('four-bit parity moment contradiction failed exact replay')
    return dict(required_zero_words=good,forbidden_zero_words=bad,exact_farkas=proof,
        covers_every_one_of_the_1024_sections=True,
        substitution='b=1-c,d=e,q=1-p; p=parity(a,c,e)',
        scope='only the exact product readout p-q with the current five coded inputs',
        input_reusing_affine_product_readouts_NOT_excluded=True)


def run(output,seconds=40,replay_lps=False):
    if not replay_lps:
        if output.exists():raise ValueError('fresh immutable product-cell proof required')
        proof=parity_obstruction()
        atomic_json(output,dict(status='all_1024_sections_exactly_infeasible_by_one_parity_identity',
            proof=proof,coefficient_cap_used=False,coefficient_solver_used=False,
            production_catalog_mutated=False,other_affine_readouts_or_other_code_charts_NOT_excluded=True))
        print('all_1024_sections_exactly_infeasible_by_one_parity_identity',flush=True);return
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable product-cell census required')
    began=time.monotonic();bits,F,valid,groups=relation_table();thresholds=(~valid).astype(np.int64)
    records=[];candidate=None
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        with gp.Model('two_state_signed_product_unbounded_LP',env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
            model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            model.Params.FeasibilityTol=1e-9
            q=model.addMVar(29,lb=-gp.GRB.INFINITY)
            inequalities=model.addMConstr(F.astype(float),q,'>',thresholds.astype(float))
            model.setObjective(0)
            for code in range(1024):
                remaining=seconds-(time.monotonic()-began)
                if remaining<.02:break
                selected=[];digit=0
                for group in groups:
                    selected.append(group[(code>>digit)&1]if len(group)==2 else group[0])
                    digit+=len(group)==2
                equalities=model.addMConstr(F[selected].astype(float),q,'=',np.zeros(18))
                model.Params.TimeLimit=min(2,remaining);model.optimize()
                record=dict(section=code,selected_zero_words=selected,status=int(model.Status))
                if model.SolCount:
                    for coefficients in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=1024):
                        try:candidate=verify_cell(tuple(map(int,coefficients)))
                        except ValueError:continue
                        break
                    record['integer_candidate_recovered']=candidate is not None
                elif model.Status==gp.GRB.INFEASIBLE:
                    record['exact_farkas']=recover_farkas(inequalities.FarkasDual,equalities.FarkasDual,F,thresholds,selected)
                records.append(record);model.remove(equalities);model.update()
                if candidate is not None:break
    all_exact=(len(records)==1024 and all(r.get('exact_farkas')for r in records))
    result=dict(format='cryptoqubo.canonical-exact-signed-product-two-state.v1',
        status='verified_seven_port_product_cell'if candidate else('all_1024_sections_exactly_infeasible'if all_exact else'partial_scan_without_verified_cell'),
        records=records,candidate=candidate,total_sections=1024,all_sections_exactly_decided=all_exact,
        coefficient_cap_used=False,production_catalog_mutated=False,
        other_affine_readouts_or_other_code_charts_NOT_excluded=True,
        seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],len(records),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);p.add_argument('--replay-lps',action='store_true')
    a=p.parse_args();run(a.output,a.seconds,a.replay_lps)
