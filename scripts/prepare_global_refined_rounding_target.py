"""Exact finite+radius-two parent adjustment of a globally refined LP point.

Only retained rows and radius-two are certified here. No arbitrary scalar
repair is promoted, and no global positivity is inferred.
"""
from pathlib import Path
from functools import reduce
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.synthesize_native_zero_basis import nearby_words,near_energies


def required_parent_units(energies,parent_energies,denominator):
    E,P=np.asarray(energies),np.asarray(parent_energies)
    if (not np.issubdtype(E.dtype,np.integer)or not np.issubdtype(P.dtype,np.integer)
            or E.shape!=P.shape or type(denominator)is not int or denominator<1 or np.any(P<0)):
        raise ValueError('aligned integer energies and nonnegative parent required')
    E,P=E.astype(np.int64),P.astype(np.int64)
    bad=E<denominator
    if np.any(P[bad]<=0):raise ValueError('a retained violation lies in the parent zero graph')
    return int(np.max((denominator-E[bad]+P[bad]-1)//P[bad]))if np.any(bad)else 0


def run(source,kernel,parent,output):
    began=time.monotonic();r=json.loads(source.read_text());k=json.loads(kernel.read_text());p=json.loads(parent.read_text())
    if output.exists()or r['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or r['source_sha256']['parent']!=hashlib.sha256(parent.read_bytes()).hexdigest():
        raise ValueError('fresh source-bound refined master required')
    if any(type(v)is not int for v in(*r['numerator_coefficients'],*p['parent_coefficients']))or type(r['denominator'])is not int:
        raise ValueError('literal exact integer numerators,parent,and denominator required')
    N=np.asarray(r['numerator_coefficients'],dtype=np.int64);P=np.asarray(p['parent_coefficients'],dtype=np.int64);D=r['denominator'];n=40
    zeros=k['complete_good_zero_words'];words=r['invalid_words'];_,Z=features(zeros,n);_,F=features(words,n)
    Z=Z.astype(np.int64);F=F.astype(np.int64)
    if N.shape!=(821,)or P.shape!=(821,)or np.any(Z@N)or np.any(Z@P):raise ValueError('required zeros changed')
    retained=required_parent_units(F@N,F@P,D)
    _,invalid=nearby_words(zeros,n);en=near_energies(N,n,zeros);ep=near_energies(P,n,zeros)
    nearby=required_parent_units(en[invalid],ep[invalid],D);units=max(retained,nearby)
    if sum(map(abs,N))+units*sum(map(abs,P))>=1<<60:raise ValueError('parent-adjustment exact energy envelope exceeded')
    total=N+units*P;common=reduce(gcd,map(int,total),D);total//=common;denominator=D//common
    if(np.any(Z@total)or np.any(F@total<denominator)or np.any(near_energies(total,n,zeros)[invalid]<denominator)
            or sum(map(abs,total))>=1<<60):raise ValueError('exact repaired target failed finite constraints')
    result=dict(status='exact_rational_all_radius_two_and_retained_word_witness',
                source_global_master_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
                parent_adjustment_numerator=units,parent_adjustment_denominator=D,
                numerator_coefficients=total.tolist(),denominator=int(denominator),physical_native_bits=n,
                complete_good_zero_words=zeros,retained_invalid_words=words,
                all_good_zero_equations_exact=True,all_retained_inequalities_exact=True,all_radius_two_inequalities_exact=True,
                minimum_retained_energy_numerator=int(np.min(F@total)),
                minimum_radius_two_energy_numerator=int(np.min(near_energies(total,n,zeros)[invalid])),
                max_coefficient_numerator=int(np.max(np.abs(total))),maxQ_approx=float(np.max(np.abs(total))/denominator),
                NOT_an_integer_coefficient_or_global_certificate=True,public_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],result['maxQ_approx'],units,D,result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','kernel','parent','output'):p.add_argument('--'+name,type=Path,required=True)
    v=p.parse_args();run(v.source,v.kernel,v.parent,v.output)
