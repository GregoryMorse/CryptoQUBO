"""Try lower-scale affine inverse relabelings while leaving parent Q unchanged."""

import argparse
from collections import Counter
import json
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


def choices(X,Y,M):
    d=len(X)-1
    # These ranges go below the prior D^2>=4M simultaneous-translation
    # regime. Rejections are scoped; no other linear direction is assumed absent.
    for c in range(2,130,2):
        a=X.copy();a[0]+=c;yield ('constant',c),a%M
        yield ('left_plus_inverse',c),(X+c*Y)%M
    for D in (2,4,8,16,32,64,128):
        if D*D>=4*M:continue
        for j in range(d):
            for k in (D,-D,3*D,-3*D):
                a=X.copy();a[j+1]+=k;yield ('one_coordinate',j,k),a%M


def run(a):
    if a.output.exists() or not 20<=a.seconds<=120 or not 1<=a.maximum<=12:
        raise ValueError('new bounded recoding output required')
    p=next(p for p in json.loads(a.catalog.read_bytes())['entries'] if
           inverse_leaf_fingerprint(p).startswith(a.fingerprint))
    C=dict(certified_chart(p),modulus=p['modulus']);n=p['variables'];M=p['modulus'];B=C['B']
    if M not in (8192,16384):raise ValueError('reviewed frontier parent required')
    L,R=C['L'],C['R'];A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    X,Y=[np.asarray([p[s+'_offset'],*p[s+'_weights']],dtype=np.int64) for s in ('left','right')]
    m_bits=M.bit_length()-2;zero=(0,)*m_bits
    interp=PowerTwoModule(m_bits)
    for col in A.T:interp.insert((pack(col),*zero[1:]))
    raw,_,_=free_basis(C);F=Mod8Basis()
    for v in raw:F.insert(v)
    reduce=F.quotient();s0=reduce(planes8(-L*((L*R-1)//M)%8));seen={s0}
    inv=np.asarray([pow(x,-1,M) if x&1 else 0 for x in range(M)],dtype=np.int64)
    deadline=time.monotonic()+a.seconds;totals=Counter();records=[];first=[];proofs=[];size_done=True
    for description,v in choices(X,Y,M):
        if time.monotonic()>=deadline or len(proofs)>=a.maximum:
            size_done=False;break
        family=description[0];totals[family+'_tested']+=1
        x=A@v;lo=x%M
        if np.any((lo&1)==0) or np.bincount(lo,minlength=M).max()!=1:continue
        totals[family+'_permutation']+=1
        y=inv[lo];r,w=interp.solve(encode((y-1)//2,m_bits))
        if r!=zero:continue
        coeff=np.asarray([2*sum((z>>j&1)<<k for k,z in enumerate(w)) for j in range(n+1)],dtype=np.int64)
        coeff[0]+=1
        yy=A@coeff
        if np.any(yy%M!=y) or np.any((x*yy-1)%M):raise AssertionError('interpolated inverse failed exact replay')
        totals[family+'_affine_inverse']+=1
        if not np.all((v[1:]!=0)|(coeff[1:]!=0)):
            totals['rejected_hidden_coordinates']+=1;continue
        q=reduce(planes8(-x*((x*yy-1)//M)%8))
        if q in seen:
            totals['seen_original_quotient_coset']+=1
            if len(first)<6:first.append(list(description))
            continue
        seen.add(q);new=construct(p,list(map(int,v)),list(map(int,coeff)))
        audit=verify(new);mfp=inverse_leaf_fingerprint(new)
        records.append(dict(rule=description,fingerprint=mfp,unit_pairs=audit['unit_pairs'],
                            remainder_bit_counts=list(map(int.bit_count,q))))
        proofs.append(new)
        print('RECODE',M,mfp[:12],description,flush=True)
    result=dict(status='finished',parent_fingerprint=inverse_leaf_fingerprint(p),parent_modulus=M,
        source_variables=n,candidate_scope_finished=size_done,counts=dict(totals),
        symmetric_examples=first,new_parent_records=records,entries=proofs,
        coefficient_frontier_variants=[],universal_recurrence=False,
        novelty_measured_against_original_parent_translation_module=True)
    atomic_json(a.output,result)
    print('RECODE END',M,len(proofs),dict(totals),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--fingerprint',required=True);p.add_argument('--seconds',type=int,default=85)
    p.add_argument('--maximum',type=int,default=6);run(p.parse_args())
