"""Explicit160-feature/160-support integer kernel recovery for medium LPs.

The legacy support-kernel80/128 guards are NOT raised. A numerical ray
supplies only a candidate support; its one-dimensional INTEGER kernel,
positive gap signs, original row binding and strict contradiction must all
replay exactly before a caller may learn a clause.
"""
from functools import reduce
from math import gcd
import numpy as np
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict


def recover(F,bounds,selected,gap_dual,zero_dual):
    if (F.ndim!=2 or F.dtype.kind not in 'biu' or not 129<=F.shape[1]<=160
            or not 1<=len(F)<=131072 or F.nbytes>32*(1 << 20)
            or np.asarray(gap_dual).shape!=(len(F),) or np.asarray(zero_dual).shape!=(len(selected),)):
        raise ValueError('explicit medium160feature original-cone/ray profile required')
    values=-np.concatenate((np.asarray(gap_dual,dtype=float),np.asarray(zero_dual,dtype=float)))
    scale=float(np.max(np.abs(values),initial=0))
    if not np.isfinite(scale) or scale<=0:return None
    positions=np.flatnonzero(np.abs(values)>scale*1e-9)
    if not 1<=len(positions)<=160:return None
    from sympy import Matrix
    from sympy.polys.matrices import DomainMatrix
    columns=np.vstack([F[i] if i<len(F) else F[selected[i-len(F)]] for i in positions]).T
    kernel=DomainMatrix.from_Matrix(Matrix(columns.tolist())).nullspace().to_Matrix()
    if kernel.rows!=1:return None
    weights=list(map(int,list(kernel.row(0))));divisor=reduce(gcd,map(abs,weights))
    if not divisor:return None
    weights=[w//divisor for w in weights]
    if next((w for i,w in zip(positions,weights) if i<len(F) and w),0)<0:weights=[-w for w in weights]
    gaps=[];gap_weights=[];zeros=[];zero_weights=[]
    for i,w in zip(positions,weights):
        if not w:continue
        if i<len(F):gaps.append(int(i));gap_weights.append(w)
        else:zeros.append(int(selected[i-len(F)]));zero_weights.append(w)
    proof=dict(gap_rows=gaps,gap_weights=gap_weights,zero_rows=zeros,zero_weights=zero_weights,
        recovery_method='explicit_medium160_integer_support_kernel',candidate_numerical_support=len(positions),
        feature_columns=F.shape[1],legacy_support_guards_UNCHANGED=True)
    try:proof['strict_integer_contradiction']=verify_farkas_conflict(F,bounds,F,proof,maximum_bigint_features=160)
    except ValueError:return None
    return proof
