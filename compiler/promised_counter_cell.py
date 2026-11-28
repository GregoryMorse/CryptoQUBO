"""Tiny multi-output care-relation LP proposals, exact full-cube acceptance.

Retain a parity AND a carry coordinate when a one-output observable cell
does not exist. The LP is only a proposer. Fixed zero outputs, all wrong
reachable codes, and global local-cube nonnegativity are checked in integers.
This is not unrestricted/global minimum quadratization.
"""
from functools import lru_cache
from fractions import Fraction
import math
import numpy as np
from scripts.polish_streaming_fixed_leaf import features


@lru_cache(maxsize=8)
def matrix(n):
    return features(np.arange(1<<n,dtype=np.uint64),n)[1].astype(np.int64)


@lru_cache(maxsize=8)
def inequalities(n):
    F=matrix(n);d=F.shape[1]
    return np.vstack((np.column_stack((-F,np.zeros(len(F)))),
        np.column_stack((np.eye(d),-np.ones(d))),
        np.column_stack((-np.eye(d),-np.ones(d)))))


def synthesize(inputs,care,*,seconds=.4,maximum_inputs=9):
    if not 1<=maximum_inputs<=10 or not 1<=inputs<=maximum_inputs or not care or any(type(w)is not int or not 0<=w<1<<inputs
            or type(v)is not int or not 0<=v<4 for w,v in care.items()):
        raise ValueError('finite exact two-output care graph required')
    if not 0<seconds<=2:
        raise ValueError('tiny bounded LP proposal required')
    from scipy.optimize import linprog
    n=inputs+2;F=matrix(n);d=F.shape[1]
    good=[w|(v<<inputs) for w,v in care.items()]
    bad=[w|(v<<inputs) for w,code in care.items() for v in range(4) if v!=code]
    # Strengthen existing global nonnegativity rows at wrong codes rather
    # than duplicate those rows for every new representative table.
    A=inequalities(n);rhs=np.zeros(len(F)+2*d);rhs[bad]=-1
    result=linprog([*([0]*d),1],A_ub=A,b_ub=rhs,
        A_eq=np.column_stack((F[good],np.zeros(len(good)))),b_eq=np.zeros(len(good)),
        bounds=[(None,None)]*d+[(0,None)],method='highs',
        options={'time_limit':seconds,'threads':1})
    if not result.success:
        return dict(status='two_output_LP_screen_NOT_exact_UNSAT',candidate=None,solver_status=int(result.status))
    for limit in (128,4096,65536):
        rational=[Fraction(float(v)).limit_denominator(limit) for v in result.x[:d]]
        denominator=math.lcm(*(v.denominator for v in rational))
        if denominator.bit_length()>40:
            continue
        q=[int(v*denominator) for v in rational];divisor=math.gcd(*q)
        if divisor:
            q=[v//divisor for v in q]
        if sum(map(abs,q))>=2**40:
            continue
        E=F@np.asarray(q,dtype=np.int64)
        if np.all(E>=0) and not np.any(E[good]) and np.all(E[bad]>=1):
            return dict(status='exact_two_output_counter_cell_verified',candidate=dict(
                variables=n,inputs=inputs,outputs=2,coefficients=q,care=sorted(care.items()),
                all_local_assignments_checked=len(F),wrong_reachable_gap=int(min(E[bad])),
                global_local_nonnegativity_proved=True,maxQ=max(map(abs,q))))
    return dict(status='two_output_numerical_proposal_failed_exact_recovery',candidate=None)
