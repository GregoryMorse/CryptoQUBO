"""Bounded SAT synthesis of one integer-affine count with a free GF(2) phase.

Only the two minor bit planes and independent free-phase bits are searched.
Every candidate is replayed on the original care chart. Native negative
answers are not independent proof certificates.
"""
from functools import reduce
import sys
from threading import Timer
import time

import numpy as np
from compiler.ternary_readout_geometry import add_integer_interval
from compiler.weighted_range_cnf import WeightedRangeCNF


def fit(problem, wanted, directions=(), *, seconds=18, centered=False, row_batch=12):
    from pysat.solvers import Solver
    A,C,N=(problem[k] for k in ('A','C','numerator'))
    D=problem['denominator']; minor=problem['minor_rows']; rows,d=A.shape
    wanted=np.asarray(wanted,dtype=np.int64)
    P=np.asarray(directions,dtype=np.int64).reshape(-1,rows).T.copy()
    if (D!=1 or not 1<=seconds<=80 or not 2<=d<=49 or not 1<=rows<=16384
            or wanted.shape!=(rows,) or not np.isin(wanted,(0,1)).all()
            or P.shape[1]>48 or not np.isin(P,(0,1)).all() or not 1<=row_batch<=24):
        raise ValueError('bounded exact unimodular phased count required')
    start=time.monotonic()
    # Interpolate affine phase using its values on the minor. Its values
    # there can be chosen to match any high-bit labels, for every phase
    # direction, because the minor is unimodular.
    R=(wanted^(C@wanted[minor]&1))
    E=P^(C@P[minor]&1)
    E=E[:,E.any(axis=0)]
    phase_count=E.shape[1]
    X=(C&1)
    cnf=WeightedRangeCNF(2*d+phase_count,maximum_variables=300000)
    low=list(range(1,d+1)); hi=list(range(d+1,2*d+1)); bits=list(range(2*d+1,2*d+phase_count+1))
    if centered:
        centered_row=2*N[0]+N[1:].sum(axis=0)
        add_integer_interval(cnf,[*low,*hi],[*centered_row,*(2*centered_row)],3,3)
    used=set()
    backend='g4' if sys.platform!='win32' else 'm22'
    status='phased_count_deadline'; fit_count=None; phase=None
    for_round=0
    with Solver(name=backend,bootstrap_with=cnf.clauses) as solver:
        cursor=len(cnf.clauses)
        for for_round in range(650):
            left=seconds-(time.monotonic()-start)
            if left<.01:break
            timer=Timer(left,solver.interrupt);timer.start()
            try:solved=solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();solver.clear_interrupt()
            if solved is None:break
            if solved is False:
                status='phased_count_native_UNSAT_not_certificate';break
            model={abs(v):int(v>0) for v in solver.get_model()}
            a=np.array([model.get(i,0) for i in low],dtype=np.int64)
            b=np.array([model.get(i,0) for i in hi],dtype=np.int64)
            t=np.array([model.get(i,0) for i in bits],dtype=np.int64)
            w=C@(a+2*b)
            want=R^(X@b&1)^(E@t&1)
            gaps=w-2*want
            bad=np.flatnonzero((gaps<0)|(gaps>1))
            if not len(bad):
                fit_count=N@(a+2*b)
                if not np.array_equal(A@fit_count,w):raise AssertionError('minor count did not replay')
                phase=want^wanted
                status='exact_phased_affine_count';break
            candidates=sorted(map(int,bad),key=lambda j:(-max(-gaps[j],gaps[j]-1),int(np.count_nonzero(C[j])),j))
            # Preserve row diversity by normalizing antipodal-equivalent
            # pressure and not adding thousands of nearly identical rows.
            fresh=[i for i in candidates if i not in used]
            if not fresh:raise AssertionError('phased count SAT violated an already encoded row')
            try:
                for i in fresh[:row_batch]:
                    z=reduce(cnf.xor,(*[hi[j] for j in np.flatnonzero(X[i])],
                                      *[bits[j] for j in np.flatnonzero(E[i])]),
                             cnf.truth if R[i] else -cnf.truth)
                    row=C[i]
                    add_integer_interval(cnf,[*low,*hi,z],[*row,*(2*row),-2],0,1)
                    used.add(i)
                    if len(cnf.clauses)>460000 or len(used)>=1800:break
            except ValueError as exc:
                if 'guard' not in str(exc):raise
                status='phased_count_memory_guard';break
            if len(cnf.clauses)>460000 or len(used)>=1800:
                status='phased_count_memory_guard';break
            for clause in cnf.clauses[cursor:]:solver.add_clause(clause)
            cursor=len(cnf.clauses)
    return dict(status=status,form=None if fit_count is None else list(map(int,fit_count)),
        phase=phase,centered=centered,independent_minor_rows=d,direction_parameters=phase_count,
        constrained_rows=len(used),SAT_clauses=len(cnf.clauses),SAT_variables=cnf.top,
        rounds=for_round+1,seconds=time.monotonic()-start)
