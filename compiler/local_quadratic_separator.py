"""Exact certificates for local cells beyond the six-variable facet table.

HiGHS proposes a separator or a sparse dual dependence. Only integer
replays are usable. An uncertified LP outcome is explicitly unresolved.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd,lcm
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning,linprog


def feature_cube(arity):
    if not 1<=arity<=7:raise ValueError('bounded local cell required')
    B=np.arange(1<<arity,dtype=np.int64)[:,None]>>np.arange(arity)&1
    return np.column_stack((B,*(B[:,i]*B[:,j] for i,j in combinations(range(arity),2)),
                            np.ones(len(B),dtype=np.int64)))


def _integer_proposals(values):
    for maximum_denominator in (128,8192,262144):
        rational=[Fraction(float(v)).limit_denominator(maximum_denominator) for v in values]
        denominator=lcm(*(v.denominator for v in rational))
        scaled=[v.numerator*(denominator//v.denominator) for v in rational]
        divisor=gcd(*scaled) or 1
        yield tuple(int(v//divisor) for v in scaled)


def replay_zero_dual(arity,cut):
    """Return the zero implication only after checking every integer moment."""
    n=1<<arity
    y={int(w):c for w,c in cut['certificate'].items()}
    if any(type(c) is not int or not c or not 0<=w<n for w,c in y.items()):
        raise ValueError('invalid integer zero certificate')
    required=tuple(sorted(w for w,c in y.items() if c<0))
    implied=tuple(sorted(w for w,c in y.items() if c>0))
    if not required or not implied or set(required)!=set(cut['required_zero_points']) or set(implied)!=set(cut['implied_zero_points']):
        raise ValueError('zero certificate support mismatch')
    if any(sum(c for w,c in y.items() if w&mask==mask) for degree in range(3)
           for axes in combinations(range(arity),degree) for mask in (sum(1<<i for i in axes),)):
        raise ValueError('zero certificate fails a quadratic moment')
    return required,implied


def separate_local_relation(arity,required,forbidden,*,seconds=2,nonnegative_on=None):
    """Cover required zeros, forbid invalid zeros, and keep all energies >=0.

    On a negative result, the returned linear combination proves that any
    nonnegative quadratic with zeros at the negative support must vanish
    at every positive support word, not just at the violating word.
    """
    F=feature_cube(arity);n,d=F.shape;universe=(1<<n)-1
    domain=universe if nonnegative_on is None else nonnegative_on
    if (any(type(v)is not int or not 0<=v<=universe for v in (required,forbidden,domain))
            or required&forbidden or (required|forbidden)&~domain):
        raise ValueError('disjoint local masks required')
    Z=np.asarray([bool(required>>i&1) for i in range(n)])
    P=np.asarray([bool(forbidden>>i&1) for i in range(n)])
    D=np.asarray([bool(domain>>i&1) for i in range(n)]);inequality=D&~Z
    def local_lp(*args,**kwargs):
        # HiGHS has its own worker pool, independent of the BLAS thread
        # count. Keep the explicitly bounded campaign at one solver worker.
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='Unrecognized options detected.*threads',category=OptimizeWarning)
            return linprog(*args,method='highs',options=dict(time_limit=seconds,threads=1),**kwargs)
    primal=local_lp(np.zeros(d),A_ub=-F[inequality],b_ub=-P[inequality].astype(int),
                    A_eq=F[Z],b_eq=np.zeros(np.count_nonzero(Z)),
                    bounds=[(None,None)]*d)
    if primal.x is not None:
        for q in _integer_proposals(primal.x):
            E=F.astype(object)@np.asarray(q,dtype=object)
            if all(e>=0 for e in E[D]) and all(e==0 for e in E[Z]) and all(e>0 for e in E[P]):
                return dict(status='verified',coefficients=q,
                            zero_truth_mask=sum(1<<i for i,e in enumerate(E) if not e),
                            nonnegative_on_mask=domain,minimum_cell_energy=min(map(int,E)),
                            full_cube_assignments_checked=n,maxQ=max(map(abs,q)))
    if primal.status!=2:
        return dict(status='unresolved_NO_certificate',lp_status=int(primal.status))
    dual=local_lp(np.zeros(n),A_eq=np.vstack((F.T,P)),b_eq=[*([0]*d),1],
                 bounds=[(None,None) if z else (0,None) if care else (0,0) for z,care in zip(Z,D)])
    if dual.x is not None:
        for y in _integer_proposals(dual.x):
            if (not any(c>0 and bad for c,bad in zip(y,P)) or any(c<0 and not z for c,z in zip(y,Z))
                    or any(c and not care for c,care in zip(y,D))):continue
            if np.any(np.asarray(y,dtype=object)@F):continue
            return dict(status='exact_zero_implication',certificate={str(i):c for i,c in enumerate(y) if c},
                        required_zero_points=[i for i,c in enumerate(y) if c<0],
                        implied_zero_points=[i for i,c in enumerate(y) if c>0],
                        contradicting_positive_points=[i for i,c in enumerate(y) if c>0 and P[i]])
    return dict(status='unresolved_NO_certificate',lp_status=int(primal.status),dual_status=int(dual.status))
