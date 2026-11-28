"""Exact batched two-column image membership over Z/(2**r), not a field.

Divide by the common 2-adic pivot ideal, eliminate one now-odd pivot, then
test the residual one-column module including its torsion. Zero matrices,
nonunit pivots, and a vanishing second pivot are included. This decides
only arithmetic labelability, never quadratic-separator feasibility.
"""
import numpy as np
from functools import lru_cache


@lru_cache(maxsize=16)
def _dyadic_tables(modulus):
    width=modulus.bit_length()-1
    valuations=np.asarray([width if x==0 else(x&-x).bit_length()-1 for x in range(modulus)])
    inverses=np.asarray([pow(x,-1,modulus)if x&1 else 0 for x in range(modulus)],dtype=np.int64)
    valuations.flags.writeable=False;inverses.flags.writeable=False
    return valuations,inverses


def batch_dyadic_two_column_span(first,second,target,modulus):
    return _batch_dyadic_two_column_span(first,second,target,modulus,maximum_rows=6)


def batch_medium_dyadic_two_column_span(first,second,target,modulus):
    """Explicit <=2048-row profile, <=512 candidates and <=2^20 entries."""
    return _batch_dyadic_two_column_span(first,second,target,modulus,maximum_rows=2048)


def _batch_dyadic_two_column_span(first,second,target,modulus,*,maximum_rows):
    A=np.asarray(first);B=np.asarray(second);T=np.asarray(target)
    if(type(modulus)is not int or not 2<=modulus<=4096 or modulus&(modulus-1)or
       maximum_rows not in(6,2048)or A.ndim!=2 or not 1<=A.shape[1]<=maximum_rows
       or B.shape!=A.shape or not 1<=len(A)<=(32768 if maximum_rows==6 else 512)
       or maximum_rows==2048 and A.size>1<<20 or
       T.ndim!=2 or T.shape[0]!=A.shape[1]or not 1<=T.shape[1]<=2 or
       any(x.dtype.kind not in 'biu'for x in(A,B,T))):
        raise ValueError('bounded exact dyadic two-column systems required')
    A=A.astype(np.int64)%modulus;B=B.astype(np.int64)%modulus;T=T.astype(np.int64)%modulus
    width=modulus.bit_length()-1;indices=np.arange(len(A));rows=A.shape[1]
    valuations,inverses=_dyadic_tables(modulus)
    joined=np.stack((A,B),axis=2);orders=valuations[joined].reshape(len(A),-1)
    pivot=np.argmin(orders,axis=1);s=orders[indices,pivot];at=pivot//2;side=pivot%2
    divisor=1<<s;reduced=modulus//divisor
    first=np.where(side[:,None]==0,A,B)//divisor[:,None]
    second=np.where(side[:,None]==0,B,A)//divisor[:,None]
    wanted=T[None,:,:]//divisor[:,None,None]
    compatible=np.all(T[None,:,:]%divisor[:,None,None]==0,axis=(1,2))
    inverse=inverses[first[indices,at]]%reduced
    residual=(second-first*inverse[:,None]*second[indices,at,None])%reduced[:,None]
    rhs=(wanted-first[:,:,None]*inverse[:,None,None]*wanted[indices,at,None,:])%reduced[:,None,None]
    residual_orders=np.minimum(valuations[residual],(width-s)[:,None])
    next_at=np.argmin(residual_orders,axis=1);t=residual_orders[indices,next_at]
    next_divisor=1<<t;order=reduced//next_divisor
    coefficient=(rhs[indices,next_at,:]//next_divisor[:,None]*
        inverses[residual[indices,next_at]//next_divisor,None])%order[:,None]
    compatible&=np.all(rhs%next_divisor[:,None,None]==0,axis=(1,2))
    compatible&=np.all(residual[:,:,None]*coefficient[:,None,:]%reduced[:,None,None]==rhs,axis=(1,2))
    # Smith pivot valuations, with width denoting a zero invariant mod2**r.
    return compatible,np.column_stack((s,np.minimum(width,s+t)))
