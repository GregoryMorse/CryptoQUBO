"""Find or rule out a four-bit correction in specified count-cell modules."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.four_bit_tangent_module import Mod16Basis,ZERO16,planes16
from compiler.three_bit_tangent_module import tangent_word
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_four_bit_dyadic_orbit import verify_orbit,verify_selected_orbit,xor_chi
from scripts.probe_wider_hub_counts import ranges


def run(a):
    if a.output.exists() or a.modulus not in (4096,8192,16384) or not 35<=a.seconds<=120:
        raise ValueError('new bounded four-bit diagnostic required')
    t0=time.monotonic();d=json.loads(a.catalog.read_bytes())
    p=next(p for p in d['entries'] if p['modulus']==a.modulus and p['target']==1)
    M,n=p['modulus'],p['variables'];C=dict(certified_chart(p),modulus=M);B,L,R=(C[k] for k in ('B','L','R'))
    rhs,chi,orbit=verify_orbit(M,L,R);xor=xor_chi(B,chi);b=Mod16Basis();labels=[];K={}
    target=planes16(rhs);scope=[];hh=None
    def add(v,x):b.insert(v);labels.append(x)
    def stage(description):
        q,w=b.solve(target)
        scope.append(dict(scope=description,ranks=b.ranks(),member=q==ZERO16,
            residual_bit_counts=list(map(int.bit_count,b.quotient()(target))),columns=b.count))
        return w

    u=np.column_stack((np.ones(len(B),dtype=np.int64),B));cols=tuple(map(pack,u.T));bank_full=True
    for j,v in enumerate(cols):add((v,0,0,0),dict(kind='affine',axis=j))
    for j in range(4,M.bit_length()-1):
        D=1<<j
        if D*D<8*M or M//D>128:continue
        vals,K[D],_=tangent_word(C,D,bits=4)
        for i,v in enumerate(vals):add(v,dict(kind='translation',D=D,column=i))
    stage('affine_and_tangents')
    for width in (2,3):
        for axes in combinations(range(n),width):
            value=pack(B[:,axes].sum(axis=1)//2)
            add((value,0,0,0),dict(kind='count',axes=axes,mask=0,offset=0))
        stage(f'unsigned_through_{width}')
    w=b.solve(target)[1]
    if w is None and a.with_wide:
        bank,hh=ranges(list(cols),0,18)
        for j,(axes,(mask,offset)) in enumerate(bank.items()):
            if j&127==0 and time.monotonic()-t0>=a.seconds-8:bank_full=False;break
            raw=(B[:,axes]^[(mask>>i)&1 for i in range(len(axes))]).sum(axis=1)-offset
            if np.any((raw<0)|(raw>3)):raise AssertionError('wide count certification was unsound')
            add((pack(raw//2),0,0,0),dict(kind='count',axes=axes,mask=mask,offset=offset))
        w=stage('with_one_orientation_of_each_centered_4_5_support')
    output=dict(parent_modulus=M,child_modulus=16*M,parent_variables=n,
        parent_fingerprint=inverse_leaf_fingerprint(p),stages=scope,derivative=xor,raw_orbit=orbit,
        wide_bank_statistics=hh,wide_columns_complete=bank_full,universal_recurrence=False)
    if w is not None and xor is not None:
        x,y=L.copy(),R.copy();keep=[]
        for j,s in enumerate(labels):
            q=sum((d>>j&1)<<i for i,d in enumerate(w))
            if not q:continue
            keep.append(dict(s,weight=q))
            if s['kind']=='affine':y+=M*q*u[:,s['axis']]
            elif s['kind']=='translation':
                D=s['D'];v,z=np.split(K[D][:,s['column']],2);x-=q*D*(u@v);y-=q*D*(u@z)
            else:
                raw=(B[:,s['axes']]^[(s['mask']>>i)&1 for i in range(len(s['axes']))]).sum(axis=1)-s['offset']
                y+=M*q*(raw//2)
        N=16*M;x%=N;y%=N
        if np.any(x*y%N!=1):raise AssertionError('four-bit correction witness failed direct product replay')
        _,h,verified=verify_orbit(M,x,y)
        i,j=xor['axes'];sg=int(xor['complement']);count_bits=sum(s['kind']=='count' for s in keep)
        if not np.array_equal((B[:,i]^B[:,j])^sg,h):raise AssertionError('translation changed the derivative chart')
        selected=verify_selected_orbit(M,x,y,B,xor)
        output.update(coefficients=keep,replay=verified,correction_count_cells=count_bits,
            orbit_states=selected['extra_orbit_bits'],selected_low_orbit=selected,
            constructed_variable_count=n+selected['high_orbit_bits']+count_bits,
            materialized_polynomial=False)
    output['seconds']=time.monotonic()-t0;atomic_json(a.output,output)
    print(json.dumps({k:v for k,v in output.items() if k!='coefficients'}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--with-wide',action='store_true')
    p.add_argument('--seconds',type=int,default=75);run(p.parse_args())
