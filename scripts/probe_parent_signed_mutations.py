"""Exact lookahead over independent sign changes of unused parent majority states."""

import argparse
from collections import Counter
from dataclasses import dataclass
from itertools import combinations,product
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import FORMAT,attach,construct,_literal_masks
from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,digit8,planes8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditioned_even_rewrite import Conditioned,bank,range_windows,scan
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import free_basis,raw_cell


@dataclass(frozen=True)
class ScopedAtom:
    axes:tuple
    mask:int
    offset:int
    bits:int
    requirements:tuple


def sign_row(n,axis,axes,old,new):
    """Integer row for the new majority in terms of old signed inputs/output."""
    delta=old^new;count=delta.bit_count();a=[0]*(n+1)
    if count in (0,3):
        a[0]=int(count==3);a[axis+1]=1-2*a[0];return a
    j=(delta if count==1 else delta^7).bit_length()-1
    sign=1 if count==1 else -1;a[0]=int(count==2);a[axis+1]=-sign
    for i,k in enumerate(axes):
        if i==j:continue
        flip=old>>i&1;a[0]+=sign*flip;a[k+1]+=sign*(1-2*flip)
    return a


def mutations(g,*,unfreeze_even=False):
    # Do not change a coordinate read by the known full correction. All
    # its cells then remain feasible at every chart in this product family.
    import json
    p=next(x for x in json.loads(g.catalog.read_bytes())['entries']
           if inverse_leaf_fingerprint(x)==g.seed['parent_fingerprint'])
    f=p['affine_port_lift'];spec=f['spec'];source=f['parent'];m,n=p['modulus'],p['variables'];d=source['variables']
    if f['format']!=FORMAT or any(len(c)!=3 for c in spec['cells']):
        raise ValueError('reviewed parallel majority parent required')
    oldports={side:np.asarray([p[side+'_offset'],*p[side+'_weights']],dtype=np.int64) for side in ('left','right')}
    frozen={j for a in (g.odd if unfreeze_even else [*g.odd,*g.inc]) for j in a.axes};masks=_literal_masks(spec)
    # Each transform has unit diagonal on the changed state or its negative.
    # Cells are parallel: all their input indices are inherited, so the
    # individual matrix replacements commute. Check coefficientwise congruence.
    def variant(req):
        temp=list(masks);A=np.eye(n+1,dtype=np.int64)
        for axis,v in req:
            k=axis-d;temp[k]=v;A[:,axis+1]=sign_row(n,axis,spec['cells'][k],masks[k],v)
        s=dict(spec,literal_masks=temp);b=attach(source,construct(source,s),s)
        for name,c in oldports.items():
            q=np.asarray([b[name+'_offset'],*b[name+'_weights']],dtype=np.int64)
            if np.any((A@q-c)%m):return None
        return b,A
    options={}
    X=np.column_stack((np.ones(len(g.B),dtype=np.int64),g.B));reports=[]
    for i,axes in enumerate(spec['cells']):
        j=d+i
        if j in frozen:continue
        options[j]=[]
        for a in sorted({masks[i],0,1,2,4}):
            if a==masks[i]:options[j].append((None,g.columns[j]));continue
            req=((j,a),);out=variant(req)
            if out is None:continue
            _,U=out;z=(g.B[:,axes]^[(a>>k)&1 for k in range(3)]).sum(axis=1)//2
            if not np.array_equal((X@U[:,j+1]),z):raise AssertionError('signed majority affine identity failed')
            v=pack(z)
            if v!=g.columns[j]:options[j].append((a,v));reports.append((j,a))
    # Unimodularity is automatic. Recheck the modular decoder transport
    # for every tuple, since the constructor may fill unused radix slots.
    checks=set()
    for row in product(*(options[j] for j in options)):
        req=tuple((j,entry[0]) for j,entry in zip(options,row) if entry[0] is not None)
        # Variant transform can test decoder maps without any proof/cube scan.
        if variant(req) is not None:checks.add(req)
    return p,options,variant,checks,reports


def as_map(parts):
    out={}
    for chunk in parts:
        for j,k in chunk:
            if out.setdefault(j,k)!=k:return None
    return out


def mutation_bank(g,options,hub,deadline,cap):
    # Bank of genuine varied functions plus stable candidates. Include
    # explicit requirements for an unchanged value if a mutable coordinate
    # is read; otherwise two selected atoms can accidentally mix charts.
    core,info=bank(g,hub,42000,deadline-44)
    src=tuple(g.columns);new=[];census=Counter();checked=0
    def add(axes,p,o,bits,req):
        new.append(ScopedAtom(axes,p,o,bits,req));census[len(axes)]+=1
    supports=[]
    for size in (2,3):
        supports.extend(a for a in combinations(range(g.n),size) if any(i in options for i in a))
    # Use the stable hub and already paid neighborhoods to constrain
    # the wider supports, not the signs that happen to work on the old chart.
    wider={a.axes for a in core if len(a.axes)>3 and any(j in options for j in a.axes)}
    for j in options:
        for a in (*g.inc,*g.odd):
            v=tuple(sorted(set(a.axes)|{j}))
            if 4<=len(v)<=6:wider.add(v)
    supports.extend(sorted(wider,key=lambda a:(len(a),a)))
    for axes in supports:
        if len(new)>=cap or time.monotonic()>=deadline-27:break
        ind=[i for i in axes if i in options];dims=[options[j] for j in ind]
        for pattern in product(*dims):
            if all(p is None for p,_ in pattern):continue
            req=tuple((j,p) for j,(p,_) in zip(ind,pattern));cols=list(src)
            for j,(_,v) in zip(ind,pattern):cols[j]=v
            if len(axes)<=3:
                x,y=map(cols.__getitem__,axes[:2]);f=x&y
                if len(axes)==3:z=cols[axes[2]];f|=(x|y)&z
                add(axes,0,0,f,req)
            else:
                for p in range(0,1<<len(axes),2):
                    for o,bits in range_windows(cols,g.full,axes,p):add(axes,p,o,bits,req)
            if len(new)>=cap or time.monotonic()>=deadline-27:break
        checked+=1
    base=[ScopedAtom(a.axes,a.mask,a.offset,a.bits,tuple((j,None) for j in a.axes if j in options)) for a in core
          if a not in set(g.inc)]
    return [*new,*base],dict(new_atoms=len(new),baseline_atoms=len(base),new_arities=dict(census),
                            supports_visited=checked,supports_available=len(supports),baseline=info)


def rebuild(parent,paid):
    m=parent['modulus'];c=dict(certified_chart(parent),modulus=m);B,L,R=(c[k] for k in ('B','L','R'))
    cols,labels,K=free_basis(c);E=Mod8Basis()
    for v in cols:E.insert(v)
    for a in paid:
        E.insert((raw_cell(B,a.axes,a.mask,a.offset)[-1],0,0))
        labels.append(dict(kind='count',axes=a.axes,mask=a.mask,offset=a.offset))
    r,w=E.solve(planes8(-L*((L*R-1)//m)%8))
    if r!=ZERO8:raise AssertionError('mutated chart lost promised correction')
    result=[dict(s,weight=k) for i,s in enumerate(labels) if (k:=digit8(w,i))]
    pr=replay_decoder(c,result,K)
    return dict(parent_modulus=m,parent_fingerprint=inverse_leaf_fingerprint(parent),child_modulus=8*m,
        coefficients=result,constructed_variable_count=parent['variables']+3+sum(x['kind']=='count' for x in result),decoder_replay=pr)


def run(a):
    if a.output.exists() or not 55<=a.seconds<=145 or not 15000<=a.cap<=70000:
        raise ValueError('fresh bounded parent mutation report required')
    g=Conditioned(a.catalog,a.seed);g.catalog=a.catalog
    p,opt,build,allowed,examples=mutations(g,unfreeze_even=a.unfreeze_even);deadline=time.monotonic()+a.seconds
    atoms,scope=mutation_bank(g,opt,a.hub,deadline,a.cap)
    def key(a):return getattr(a,'requirements',())
    def valid(rows):
        F=as_map(map(key,rows));return F is not None and tuple(sorted((j,k) for j,k in F.items() if k is not None)) in allowed
    def banned(rows,inc):
        changed={j for a in rows for j,k in key(a) if k is not None}
        return sum(1<<i for i,b in enumerate(inc) if changed.intersection(b.axes))
    q,log=scan(g,g.inc,atoms,deadline,with_triples=a.triples,choice_key=key,compatible=valid,ban_mask=banned)
    outcome=dict(status='finished',original_parent=inverse_leaf_fingerprint(p),parent_modulus=g.M,
        mutation_geometries=len(allowed),individual_changes=examples,bank=scope,search=log,best=None,
        unfreeze_even=a.unfreeze_even)
    if q is not None:
        R=as_map(map(key,q));req=tuple(sorted((j,k) for j,k in R.items() if k is not None));v=build(req)
        if v is None:raise AssertionError('invalid full parent label transfer')
        new,_=v;point=rebuild(new,[*g.odd,*q]);outcome.update(best=point,new_parent=new,chosen_mutations=req)
    atomic_json(a.output,outcome)
    print('MUTATED',g.M,len(allowed),scope['new_atoms'],None if q is None else outcome['best']['constructed_variable_count'],log,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--hub',type=int,default=0)
    p.add_argument('--seconds',type=int,default=124);p.add_argument('--cap',type=int,default=42000)
    p.add_argument('--triples',action='store_true');p.add_argument('--unfreeze-even',action='store_true');run(p.parse_args())
