"""Two-bit dyadic lift geometry with exact mod-four source certificates."""
import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,planes,tangent4
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def scalar(lam,v):
    a,b=lam;c,d=v
    return ((a&c).bit_count()+2*((a&d).bit_count()+(b&c).bit_count()))%4


def dual_module(basis,target,residual):
    lo,hi=residual
    if lo:
        q=1<<(lo.bit_length()-1)
        for p,(v,_) in sorted(basis.unit.items()):
            if (q&v[0]).bit_count()&1:q^=1<<p
        lam=(0,q)
    elif hi:
        q=1<<(hi.bit_length()-1)
        for p,(v,_) in sorted(basis.even.items()):
            if (q&v).bit_count()&1:q^=1<<p
        t=0
        for p,(v,_) in sorted(basis.unit.items()):
            value=scalar((q,t),v)
            if value&1:raise AssertionError('dual does not annihilate doubled unit')
            if value:t^=1<<p
        lam=(q,t)
    else:raise ValueError('no exclusion for a contained target')
    if not scalar(lam,target):raise AssertionError('dual module functional did not separate target')
    return lam


def run(source,output,seconds,bank):
    raw=json.loads(source.read_bytes()); child=raw['best']['certificate']
    anchor=child['affine_port_lift']['parent']; M=anchor['modulus']; d=anchor['variables']
    if output.exists() or M!=32768 or not 10<=seconds<=100:
        raise ValueError('new bounded two-bit probe rooted at 32768 required')
    ctx=dict(certified_chart(anchor),modulus=M);B,L,R=(ctx[k] for k in ('B','L','R'))
    target=planes(-L*((L*R-1)//M)%4); ordinary=[(1<<len(B))-1,*[pack(b) for b in B.T]]
    scales=[1<<s for s in range((M.bit_length())//2,M.bit_length()-1)]
    report=dict(status='running',modulus=M,next_modulus=4*M,parent_variables=d,
        parent_fingerprint=inverse_leaf_fingerprint(anchor),complete_rows=len(B),rows_scanned=[],
        block_scope='regular scales D^2>=2M; opposite signed free increments; parallel count outputs')
    atomic_json(output,report)
    basis=Mod4Basis(witness=bank=='actual'); labels=[]; original=[]
    def insert(v,name):
        basis.insert(v);labels.append(name);original.append(v)
    for i,x in enumerate(ordinary):insert((x,0),('affine',i))
    scale_rows=[]
    for scale in scales:
        columns,diag=tangent4(ctx,scale);scale_rows.append(diag)
        for i,v in enumerate(columns):insert(v,('tangent_generator',scale,i))
    report['scales']=scale_rows
    terms={p:ordinary[p[0]+1]&ordinary[p[1]+1] for p in combinations(range(d),2)}
    for k,v in terms.items():insert((v,0),('and',*k))
    last=time.monotonic()+seconds
    if bank=='actual':
        spec=child['affine_port_lift']['spec']
        for j,(cell,p,s) in enumerate(zip(spec['cells'],spec['literal_masks'],spec['count_offsets'])):
            T=B[:,cell]^[(p>>i)&1 for i in range(len(cell))]
            count=T.sum(axis=1)-s
            if min(count)<0 or max(count)>3:raise AssertionError('known signed 65536 count lost its range')
            insert((pack(count//2),0),('existing_signed_count',j))
        scanned=0
        for cell in combinations(range(d),3):
            a,b,c=cell; q=terms[a,b]^terms[a,c]^terms[b,c]
            insert((q,0),('majority',*cell)); scanned+=1
            if scanned&127==0:
                if time.monotonic()>=last or basis.solve(target)[0]==ZERO:break
        residual,witness=basis.solve(target)
        row=dict(bank=bank,ranks=basis.ranks(),tested_majorities=scanned,
                complete_unsigned_majority_census=scanned==comb(d,3),
                reachable=residual==ZERO,original_columns=len(original))
        if witness is not None:
            vals=[(i,((witness[0]>>i)&1)+2*((witness[1]>>i)&1)) for i in range(len(labels))
                  if (witness[0]|witness[1])>>i&1]
            check=ZERO
            for i,k in vals:
                for _ in range(k):check=add4(check,original[i])
            if check!=target:raise AssertionError('complete mod-four solution failed replay')
            row['solution']=[dict(column=labels[i],coefficient=k) for i,k in vals]
            row['cell_terms']=sum(labels[i][0] in ('and','majority','existing_signed_count') for i,_ in vals)
        elif row['complete_unsigned_majority_census']:
            lam=dual_module(basis,target,residual)
            if any(scalar(lam,v) for v in original):raise AssertionError('inexact actual-bank exclusion')
            row['verified_module_exclusion']=True
            row['dual_lambda_hex']=list(map(hex,lam))
        report['rows_scanned'].append(row)
    else:
        basis.forget_witnesses()
        for degree in (3,4):
            count=0
            def exact_values():
                for c in combinations(range(d),degree):
                    yield (terms[c[:2]]&ordinary[c[2]+1]) if degree==3 else (terms[c[:2]]&terms[c[2:]])
            for v in exact_values():
                basis.insert((0,v));count+=1
                if count&255==0 and (time.monotonic()>=last or basis.solve(target)[0]==ZERO):break
            residual,_=basis.solve(target)
            row=dict(degree=degree,ranks=basis.ranks(),monomials=count,nominal_monomials=comb(d,degree),
                     complete=count==comb(d,degree),reachable_relaxation=residual==ZERO)
            # Cubic must be complete before a quartic exclusion can be used.
            if residual!=ZERO and row['complete']:
                lam=dual_module(basis,target,residual)
                early=(terms[c[:2]]&ordinary[c[2]+1] for c in combinations(range(d),3)) if degree==4 else ()
                if (any(scalar(lam,v) for v in original) or any(scalar(lam,(0,v)) for v in early)
                        or any(scalar(lam,(0,v)) for v in exact_values())):
                    raise AssertionError('relaxation exclusion failed independent row-functional replay')
                row.update(verified_module_exclusion=True,dual_lambda_hex=list(map(hex,lam)),
                           target_dual_value=scalar(lam,target))
            report['rows_scanned'].append(row)
            print('MOD4 DEGREE',{k:v for k,v in row.items() if k!='dual_lambda_hex'},flush=True)
            if residual==ZERO or not row['complete']:break
    report['status']='two_bit_tangent_module_screen_complete'
    atomic_json(output,report)
    print('MOD4 BLOCK',bank,[{k:v for k,v in row.items() if k not in ('dual_lambda_hex','solution')} for row in report['rows_scanned']],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=70)
    p.add_argument('--bank',choices=('actual','relaxed'),required=True)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.bank)
