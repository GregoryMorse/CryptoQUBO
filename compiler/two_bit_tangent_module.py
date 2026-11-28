"""Bit-sliced exact Z/4Z lifting geometry for two simultaneous high bits."""
from collections import defaultdict

import numpy as np

from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import kernel_mod_power_two


ZERO=(0,0)


def add4(a,b):
    return a[0]^b[0],a[1]^b[1]^(a[0]&b[0])


def neg4(a):
    return a[0],a[1]^a[0]


def planes(v):
    return pack(v&1),pack(v>>1&1)


class Mod4Basis:
    """Unit pivots, then residual even generators. No field division by 2."""
    def __init__(self,witness=True):
        self.unit={};self.even={};self.count=0;self.witness=witness

    def _even(self,high,coeff):
        while high:
            p=high.bit_length()-1
            if p not in self.even:
                self.even[p]=(high,coeff);return
            row,old=self.even[p]; high^=row
            if self.witness:coeff=add4(coeff,neg4(old))

    def insert(self,v):
        coeff=((1<<self.count),0) if self.witness else ZERO
        self.count+=1
        while v[0]:
            p=v[0].bit_length()-1
            if p not in self.unit:
                self.unit[p]=(v,coeff)
                self._even(v[0],(0,coeff[0])) # twice the new generator
                return
            row,old=self.unit[p];v=add4(v,neg4(row))
            if self.witness:coeff=add4(coeff,neg4(old))
        self._even(v[1],coeff)

    def solve(self,v):
        coeff=ZERO
        while v[0]:
            p=v[0].bit_length()-1
            if p not in self.unit:return v,None
            row,old=self.unit[p];v=add4(v,neg4(row))
            if self.witness:coeff=add4(coeff,old)
        high=v[1]
        while high:
            p=high.bit_length()-1
            if p not in self.even:return (0,high),None
            row,old=self.even[p];high^=row
            if self.witness:coeff=add4(coeff,old)
        return ZERO,coeff

    def ranks(self):return len(self.unit),len(self.even)

    def quotient(self):
        """A frozen canonical reducer, also for nonzero low remainders."""
        unit=tuple((1<<p,neg4(v)) for p,(v,_) in sorted(self.unit.items(),reverse=True))
        even=tuple((1<<p,v) for p,(v,_) in sorted(self.even.items(),reverse=True))
        def high_reduce(high):
            for b,v in even:
                if high&b:high^=v
            return high
        def reduce(v):
            for b,g in unit:
                if v[0]&b:v=add4(v,g)
            return v[0],high_reduce(v[1])
        return reduce,high_reduce

    def forget_witnesses(self):
        self.unit={p:(v,ZERO) for p,(v,_) in self.unit.items()}
        self.even={p:(v,ZERO) for p,(v,_) in self.even.items()}
        self.witness=False


def tangent4(context,D,*,with_kernel=False):
    M=context['modulus'];L=context['L'];R=context['R']; B=context['B']
    if D*D<2*M or D&(D-1) or M%D or not 2<=M//D<=128:
        raise ValueError('reviewed two-bit translation scale required')
    T=M//D; A=np.column_stack((np.ones(len(B),dtype=np.int64),B)); d=A.shape[1]
    groups=defaultdict(list)
    for i,x in enumerate(L%D):groups[int(x)].append(i)
    later,first=[],[]
    for ids in groups.values():
        later.extend(ids[1:]);first.extend([ids[0]]*(len(ids)-1))
    rows=np.zeros((len(B)+len(later),2*d),dtype=np.int32)
    rows[:len(B),:d]=(R[:,None]*A)%T;rows[:len(B),d:]=(L[:,None]*A)%T
    rows[len(B):,:d]=A[later]-A[first]
    K,pivots=kernel_mod_power_two(rows,T,output_multiplier=4)
    f=A@K[:d];g=A@K[d:];diff=R[:,None]*f+L[:,None]*g
    if np.any(diff%T) or np.any((f-g)&1) or np.any((f[later]-f[first])%T):
        raise AssertionError('two-bit congruence generators did not replay')
    shifted=diff//T
    if D*D==2*M:shifted+=2*(f&1)
    # delta is ADDED to the desired right-hand correction after a shift.
    delta=(-L[:,None]*shifted)%4
    report=dict(scale=D,T=T,columns=len(K),rows=len(rows),pivots=len(pivots))
    columns=[planes(v) for v in delta.T]
    return (columns,report,K) if with_kernel else (columns,report)
