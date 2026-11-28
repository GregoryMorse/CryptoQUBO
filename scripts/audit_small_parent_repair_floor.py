"""Exact one-word coefficient floor for a fixed scalar repair family."""
from pathlib import Path
from fractions import Fraction
from math import ceil
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json


def derive(P,Q,word,n,cap=128,minimum_energy=0):
    if (not 1<=n<=44 or type(word)is not int or not 0<=word<1<<n or type(cap)is not int or cap<1
            or len(P)!=len(Q)or len(P)!=n*(n+1)//2+1 or any(type(v)is not int for v in(*P,*Q))):
        raise ValueError('aligned literal integer quadratics required')
    p,q=evaluate(P,word,n),evaluate(Q,word,n)
    if p<=0 or q>=minimum_energy or minimum_energy not in(0,1):raise ValueError('violated required energy at a positive-parent word required')
    bound=Fraction(minimum_energy-q,p);integer_bound=ceil(bound)
    candidates=[]
    for j,(a,b)in enumerate(zip(Q[:-1],P[:-1])):
        if not b:continue
        sign=1 if b>0 else -1
        lower=sign*a+abs(b)*bound
        if lower>0:candidates.append((lower,j,a,b,sign))
    if not candidates:raise ValueError('no monotone nonconstant coefficient floor at this witness')
    lower,j,a,b,sign=max(candidates)
    integer_lower=sign*a+abs(b)*integer_bound
    return dict(status='fixed_scalar_repair_family_excluded_at_coefficient_cap'if lower>cap else'coefficient_floor_only_NOT_exclusion',
                word=word,parent_energy=p,original_energy=q,
                required_minimum_energy_at_word=minimum_energy,
                real_multiplier_necessary_lower_bound=[bound.numerator,bound.denominator],
                integer_multiplier_necessary_lower_bound=integer_bound,
                nonconstant_coefficient_index=j,original_coefficient=a,parent_coefficient=b,sign=sign,
                nonconstant_maxQ_necessary_lower_bound_real=[lower.numerator,lower.denominator],
                nonconstant_maxQ_necessary_lower_bound_integer=integer_lower,cap=cap,
                argument='The required energy at this literal word bounds lambda below. Above that bound,the selected signed nonconstant coefficient is positive and increasing,so its magnitude is at least the displayed floor.',
                scope='This fixed pair of polynomials P,Q and scalar multiplier only;not other separators,charts,or all encodings.')


def run(recovery,parent,global_report,output):
    r=json.loads(recovery.read_text());p=json.loads(parent.read_text());g=json.loads(global_report.read_text())
    if output.exists()or g['recovery_sha256']!=hashlib.sha256(recovery.read_bytes()).hexdigest():
        raise ValueError('fresh bound-to-primal global counterexample report required')
    P=tuple(p['parent_coefficients']);proofs=[]
    for case in g['cases']:
        query=case['query']
        if query.get('word')is None:continue
        Q=tuple(r['records'][case['record_index']]['coefficients']);word=query['word'];multiplier=case['parent_multiplier']
        a,b=evaluate(P,word,40),evaluate(Q,word,40)
        if a!=query['parent_energy']or b+multiplier*a!=query['candidate_energy']or query['candidate_energy']>0:
            raise ValueError('Gurobi counterexample failed independent exact replay')
        proofs.append(derive(P,Q,word,40))
    atomic_json(output,dict(status='exact_fixed_scalar_parent_repair_floors_verified',proofs=proofs,
        source_recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),
        source_global_report_sha256=hashlib.sha256(global_report.read_bytes()).hexdigest(),
        source_parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),public_catalog_mutated=False))
    print([(p['status'],p['nonconstant_maxQ_necessary_lower_bound_real'],p['nonconstant_maxQ_necessary_lower_bound_integer'])for p in proofs],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('recovery','parent','global-report','output'):p.add_argument('--'+name,type=Path,required=True)
    v=p.parse_args();run(v.recovery,v.parent,v.global_report,v.output)
