"""Exact arithmetic compiler for small trace-preserving decoder perturbations.

Change the two readouts by +s(z) and -s(z), with s supported on one or
two literals. The trace stays fixed on the entire cube. Coverage becomes
an intersection of finite delta masks, not a QUBO-feasibility claim.
"""
from math import gcd

import numpy as np


def prepare(decoder):
    n=decoder['variables'];m=decoder['modulus'];arrays=[]
    if not 2<=n<=18 or not 3<=m<=127:raise ValueError('bounded small-trace geometry required')
    for side in ('left','right'):
        v=np.array([decoder[side+'_offset']],dtype=np.int64)
        for w in decoder[side+'_weights']:v=np.concatenate((v,(v+w)%m))
        arrays.append(v%m)
    L,R=arrays;tr=(L+R)%m
    bins=[np.flatnonzero(tr==i) for i in range(m)]
    unit_traces=[(a,bins[(a+pow(a,-1,m))%m]) for a in range(1,m) if gcd(a,m)==1]
    return dict(left=L,trace_bins=unit_traces,modulus=m,variables=n)


def covering_deltas(geometry,axes,flips):
    """All delta assignments for which the sheared decoder covers the units."""
    k=len(axes);m=geometry['modulus'];L=geometry['left']
    if not 1<=k<=2 or len(set(axes))!=k or not 0<=flips<1<<k or any(not 0<=a<geometry['variables'] for a in axes):
        raise ValueError('one or two distinct literal shears required')
    z=np.arange(m,dtype=np.int64)
    valid=np.ones((m,)*k,dtype=bool)
    sums=(z[:,None]+z[None,:])%m if k==2 else None
    for x,words in geometry['trace_bins']:
        # If trace(w)=x+x^-1, shifting L(w) to x forces R(w)=x^-1.
        patterns=np.full(len(words),flips,dtype=np.int64)
        for i,axis in enumerate(axes):patterns^=((words>>axis)&1)<<i
        allowed=np.zeros((1<<k,m),dtype=bool);allowed[patterns,(x-L[words])%m]=True
        if allowed[0,0]:continue
        if k==1:valid&=allowed[1]
        else:valid&=allowed[1,:,None]|allowed[2,None,:]|allowed[3,sums]
        if not np.any(valid):break
    return [tuple(map(int,c)) for c in np.argwhere(valid)]


def shear(decoder,axes,flips,deltas):
    m=decoder['modulus']
    if len(axes)!=len(deltas):raise ValueError('one delta per literal')
    child=dict(decoder,left_weights=list(decoder['left_weights']),right_weights=list(decoder['right_weights']))
    for i,(axis,value) in enumerate(zip(axes,deltas)):
        neg=flips>>i&1;linear=(1-2*neg)*value
        child['left_offset']=(child['left_offset']+neg*value)%m
        child['right_offset']=(child['right_offset']-neg*value)%m
        child['left_weights'][axis]=(child['left_weights'][axis]+linear)%m
        child['right_weights'][axis]=(child['right_weights'][axis]-linear)%m
    child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
    return child
