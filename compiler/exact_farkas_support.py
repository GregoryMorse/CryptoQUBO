"""Recover exact Farkas directions from a possibly multidimensional kernel.

Floating coordinates propose a rational combination only. Acceptance always
requires the caller's exact coefficient cancellation and sign/RHS checks.
"""
from fractions import Fraction
from math import lcm
import numpy as np


def recover_direction(columns,proposed,acceptable):
    if not columns:return None
    rows=len(proposed)
    if any(len(c)!=rows for c in columns):raise ValueError('aligned kernel columns required')
    for c in columns:
        for sign in(1,-1):
            v=[sign*int(a)for a in c]
            if acceptable(v):return v
    if len(columns)>32:return None
    scales=[max(map(abs,c),default=0)for c in columns]
    if not all(scales):raise ValueError('nonzero exact kernel columns required')
    matrix=np.asarray([[float(Fraction(int(c[i]),scale))for c,scale in zip(columns,scales)]for i in range(rows)])
    target=np.asarray(proposed,dtype=float);target/=max(1.,float(np.max(np.abs(target))))
    coefficients=np.linalg.lstsq(matrix,target,rcond=None)[0]
    if not np.all(np.isfinite(coefficients)):return None
    for bound in(1000,10**6,10**9):
        rational=[Fraction(float(a)).limit_denominator(bound)/int(scale)
                  for a,scale in zip(coefficients,scales)]
        denominator=lcm(*(a.denominator for a in rational))
        if denominator.bit_length()>4096:continue
        integers=[a.numerator*(denominator//a.denominator)for a in rational]
        v=[sum(int(a)*int(c[i])for a,c in zip(integers,columns))for i in range(rows)]
        if acceptable(v):return v
    return None
