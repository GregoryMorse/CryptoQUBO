"""Construct smaller arithmetic decoders by pinning common inverse fibers."""
from itertools import combinations

import numpy as np


def common_sections(labels,n,max_pins=3):
    """Find all small constant pin assignments available in EVERY unit fiber."""
    words=np.flatnonzero(labels>=0);units=labels[words]
    order=np.argsort(units,kind='stable');words=words[order];units=units[order]
    starts=np.r_[0,np.flatnonzero(np.diff(units))+1]
    if not len(words):return
    for size in range(min(max_pins,n-2),0,-1):
        for axes in combinations(range(n),size):
            patterns=sum((((words>>j)&1)<<i for i,j in enumerate(axes)),np.zeros(len(words),dtype=np.int64))
            masks=np.bitwise_or.reduceat(np.uint16(1)<<patterns,starts)
            common=int(np.bitwise_and.reduce(masks))
            for bits in range(1<<size):
                if not common>>bits&1:continue
                selected=words[patterns==bits];present=labels[selected]
                representatives=selected[np.r_[0,np.flatnonzero(np.diff(present))+1]]
                yield axes,bits,representatives,len(selected)


def shrink(decoder,axes,bits,seed):
    n=decoder['variables'];m=decoder['modulus'];removed=set(axes);kept=[i for i in range(n) if i not in removed]
    child=dict(decoder,variables=len(kept),pinned_coordinates=list(axes),pinned_bits=int(bits))
    for s in ('left','right'):
        W=decoder[s+'_weights']
        child[s+'_weights']=[int(W[j]) for j in kept]
        child[s+'_offset']=int((decoder[s+'_offset']+sum(W[j] for i,j in enumerate(axes) if bits>>i&1))%m)
    child['auxiliary_bits']=sum(not a and not b for a,b in zip(child['left_weights'],child['right_weights']))
    selected=sum((((seed>>j)&1)<<i for i,j in enumerate(kept)),np.zeros(len(seed),dtype=np.int64))
    return child,selected


def feasibility_key(decoder):
    """Deduplicate only permutation and independent Boolean complement gauges."""
    m=decoder['modulus'];L=decoder['left_offset'];R=decoder['right_offset'];cols=[]
    for a,b in zip(decoder['left_weights'],decoder['right_weights']):
        neg=((-a)%m,(-b)%m)
        if neg<(a,b):L+=a;R+=b;cols.append(neg)
        else:cols.append((a,b))
    return m,L%m,R%m,tuple(sorted(cols))
