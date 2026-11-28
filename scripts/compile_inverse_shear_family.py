"""Certify an entire parameterized affine inverse-shear family by finite differences."""

import argparse
import json
from math import comb
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.affine_inverse_recode import construct,verify
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.power_two_module import PowerTwoModule,encode
from compiler.three_bit_tangent_module import Mod8Basis,planes8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_weighted_rewrite import free_basis


def newton_table(samples,modulus):
    """Integer forward differences; no inversion of factorials in a dyadic ring."""
    a=np.asarray(samples,dtype=np.int64)%modulus;d=[]
    while len(a):
        d.append(a[0].tolist());a=(a[1:]-a[:-1])%modulus
    return d


def evaluate(table,k,modulus):
    return (np.asarray([comb(k,j)%modulus for j in range(len(table))],dtype=np.int64)
             @np.asarray(table,dtype=np.int64))%modulus


def instantiate(parent,family,k):
    """Build a typed parent for one parameter, without another affine solve."""
    m=parent['modulus'];s=family['step']
    if (type(k) is not int or k<0 or not family.get('complete_family')
            or family.get('parent_fingerprint')!=inverse_leaf_fingerprint(parent)):
        raise ValueError('shear formula is not certified for this parent or parameter')
    k%=m//s
    x,y=[np.asarray([parent[z+'_offset'],*parent[z+'_weights']],dtype=np.int64) for z in ('left','right')]
    return construct(parent,((x+(k*s)*y)%m).tolist(),evaluate(family['right_newton_coefficients'],k,m).tolist())


def instantiate_from_report(parent,report,step,k):
    entry=next((r for r in report['records'] if r['step']==step),None)
    if entry is None:raise ValueError('requested shear step is not in the report')
    return instantiate(parent,dict(entry,parent_fingerprint=report['parent_fingerprint']),k)


def derive(C,step,*,even_coefficients=True):
    m=C['modulus'];B=C['B'];L,R=C['L'],C['R'];width=B.shape[1]+1
    if (m& (m-1) or not 2<=step<m or step&(step-1) or m>32768
            or m>2 and np.any((L*R-1)%m)):
        raise ValueError('verified dyadic units and power-of-two shear step required')
    r=m.bit_length()-1;s=step.bit_length()-1;degree=(r-1)//s
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    digits=r-int(even_coefficients);G=PowerTwoModule(digits)
    for a in A.T:G.insert((pack(a),*([0]*(digits-1))))
    inv=np.asarray([pow(k,-1,m) if k&1 else 0 for k in range(m)],dtype=np.int64)
    vals=[]
    for k in range(degree+1):
        u=(L+k*step*R)%m;want=inv[u]
        _,z=G.solve(encode((want-1)//2 if even_coefficients else want,digits))
        if z is None:
            return dict(complete_family=False,step=step,degree_cap=degree,first_failed_parameter=k,
                        even_coefficients=even_coefficients)
        v=np.asarray([sum((p>>j&1)<<i for i,p in enumerate(z)) for j in range(width)],dtype=np.int64)
        if even_coefficients:v*=2;v[0]+=1
        if np.any(A@v%m!=want):raise AssertionError('finite-difference sample failed original chart')
        vals.append(v)
    return dict(complete_family=True,step=step,degree_cap=degree,interpolation_points=degree+1,
                even_coefficients=even_coefficients,
                right_newton_coefficients=newton_table(vals,m))


def run(a):
    if a.output.exists() or not 0<=a.scan_seconds<=80:
        raise ValueError('bounded fresh inverse-shear family report required')
    p=next(x for x in json.loads(a.catalog.read_bytes())['entries']
           if inverse_leaf_fingerprint(x).startswith(a.fingerprint));m=p['modulus']
    chart=dict(certified_chart(p),modulus=m);B=chart['B'];L,R=chart['L'],chart['R']
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    x,y=[np.asarray([p[s+'_offset'],*p[s+'_weights']],dtype=np.int64) for s in ('left','right')]
    F=Mod8Basis();cols,_,_=free_basis(chart)
    for q in cols:F.insert(q)
    mod=F.quotient();old=mod(planes8(-L*((L*R-1)//m)%8));deadline=time.monotonic()+a.scan_seconds
    reports=[];novel={};complete=0
    for step in a.steps:
        outcome=derive(chart,step,even_coefficients=not a.unrestricted)
        outcome['canonical_parameters']=m//step
        outcome['parent_fingerprint']=inverse_leaf_fingerprint(p)
        if outcome['complete_family']:
            valid=0;skipped=0;classes={};table=outcome['right_newton_coefficients']
            # The formula is proved for all k, irrespective of how much of
            # this separate lift-geometry diagnostic fits in the time cap.
            for k in range(m//step):
                if time.monotonic()>=deadline:break
                v=(x+step*k*y)%m;w=evaluate(table,k,m)
                u,t=A@v,A@w
                if np.any((u*t-1)%m):raise AssertionError('generated shear failed original integer relation')
                if not np.all((v[1:]!=0)|(w[1:]!=0)):skipped+=1;continue
                valid+=1;q=mod(planes8(-u*((u*t-1)//m)%8));classes.setdefault(q,k)
                if q!=old and q not in novel and len(novel)<8:
                    point=instantiate(p,outcome,k);audit=verify(point)
                    novel[q]=(step,k,point,audit['unit_pairs'])
            outcome.update(geometry_checked=valid,hidden_coordinate_rejections=skipped,
                geometry_complete=valid+skipped==m//step,original_translation_quotient_classes=len(classes),
                canonical_parameter_examples=list(classes.values())[:16]);complete+=1
        reports.append(outcome)
        print('SHEAR FAMILY',m,{k:v for k,v in outcome.items() if k!='right_newton_coefficients'},flush=True)
    output=dict(status='finished',parent_modulus=m,parent_fingerprint=inverse_leaf_fingerprint(p),
        proved_families=complete,records=reports,
        representative_recodes=[dict(step=s,parameter=k,unit_pairs=n,fingerprint=inverse_leaf_fingerprint(q))
                                for s,k,q,n in novel.values()],
        entries=[q for _,_,q,_ in novel.values()],coefficient_frontier_variants=[],uniform_width_recurrence=False)
    atomic_json(a.output,output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--fingerprint',required=True);p.add_argument('--steps',type=int,nargs='+',required=True)
    p.add_argument('--scan-seconds',type=int,default=67);p.add_argument('--unrestricted',action='store_true')
    run(p.parse_args())
