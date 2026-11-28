#!/usr/bin/env python3
"""Recover exact Farkas integers from numerical SUPPORT, not rounded weights.

Only independently verified moment identities are returned. Fraction-free
integer nullspace reconstruction can recover circuits whose coefficients
exceed the old10^12 rounding guard. Native time limits and finite support/
bit-size guards keep the optional recovery bounded; failure remains UNKNOWN.
"""
from __future__ import annotations

import math
import signal
import time

import numpy as np

from scripts.search_ternary_context_product_cell import verify_conditional_farkas,recover_conditional_farkas


def recover_from_support(inequality_dual,zero_dual,matrix,thresholds,selected,seconds=2):
    if not 0<seconds<=5:
        raise ValueError('bounded exact support recovery required')
    began=time.monotonic();alpha=-np.asarray(inequality_dual);beta=-np.asarray(zero_dual)
    diagnostic=dict(method='fraction-free integer nullspace of numerical active row support',status='unknown')
    if len(alpha)!=len(matrix) or len(beta)!=len(selected) or not np.all(np.isfinite(np.r_[alpha,beta])):
        return None,dict(diagnostic,reason='malformed_numeric_ray')
    installed=False;previous_handler=None

    def alarm(_signum,_frame):
        raise TimeoutError('exact support recovery wall limit')

    try:
        if hasattr(signal,'SIGALRM') and signal.getitimer(signal.ITIMER_REAL)==(0,0):
            previous_handler=signal.signal(signal.SIGALRM,alarm)
            signal.setitimer(signal.ITIMER_REAL,seconds);installed=True
        import sympy as sp
        from sympy.polys.matrices import DomainMatrix
        for tolerance in (1e-8,1e-11):
            arows=list(map(int,np.flatnonzero(np.abs(alpha)>tolerance)))
            bslots=list(map(int,np.flatnonzero(np.abs(beta)>tolerance)))
            support=arows+[int(selected[j]) for j in bslots]
            diagnostic['active_rows']=len(support)
            if not arows or len(support)>180:
                diagnostic['reason']='finite_support_guard';continue
            if time.monotonic()-began>seconds:
                raise TimeoutError('exact support recovery wall limit')
            moment_matrix=sp.Matrix(matrix[support].T.tolist())
            basis=DomainMatrix.from_Matrix(moment_matrix,fmt='sparse').nullspace().to_Matrix().tolist()
            diagnostic['kernel_dimension']=len(basis)
            for row in basis:
                if any(int(v)!=v for v in row):
                    raise AssertionError('integer-domain nullspace unexpectedly fractional')
                weights=[int(v) for v in row]
                divisor=math.gcd(*weights) or 1;weights=[v//divisor for v in weights]
                if max((abs(v).bit_length() for v in weights),default=0)>512:
                    diagnostic['reason']='finite_integer_bit_guard';continue
                for orientation in (1,-1):
                    oriented=[orientation*v for v in weights]
                    if any(v<0 for v in oriented[:len(arows)]):
                        continue
                    proof=dict(inequality_weights=[(i,v) for i,v in zip(arows,oriented[:len(arows)]) if v],
                        zero_weights=[(int(selected[j]),v) for j,v in zip(bslots,oriented[len(arows):]) if v],
                        positive_rhs=sum(v*int(thresholds[i]) for i,v in zip(arows,oriented[:len(arows)])),
                        coefficient_cap_required=False)
                    if verify_conditional_farkas(proof,matrix,thresholds,selected):
                        diagnostic.update(status='verified',maximum_integer_bits=max(abs(v).bit_length() for v in oriented),
                                          seconds=time.monotonic()-began)
                        return proof,diagnostic
            diagnostic['reason']='no_sign_compatible_kernel_basis_vector'
    except TimeoutError:
        diagnostic['reason']='exact_recovery_time_limit'
    finally:
        if installed:
            signal.setitimer(signal.ITIMER_REAL,0)
            signal.signal(signal.SIGALRM,previous_handler)
    diagnostic['seconds']=time.monotonic()-began
    return None,diagnostic


def recover_sparse_dual(env,matrix,thresholds,selected,seconds=1):
    """Seek a lower-height contradiction via a small normalized dual LP."""
    import gurobipy as gp
    if not 0<seconds<=3:
        raise ValueError('bounded sparse-dual recovery required')
    began=time.monotonic();diagnostic=dict(method='normalized dual LP, minimizing zero-row L1')
    with gp.Model('sparse_exact_farkas_recovery',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
        model.Params.TimeLimit=seconds;model.Params.FeasibilityTol=1e-9
        alpha=model.addMVar(len(matrix),lb=0)
        beta=model.addMVar(len(selected),lb=-gp.GRB.INFINITY)
        absolute=model.addMVar(len(selected),lb=0)
        model.addConstr(absolute>=beta);model.addConstr(absolute>=-beta)
        model.addConstr(matrix.T.astype(float)@alpha+matrix[selected].T.astype(float)@beta==0)
        model.addConstr(np.asarray(thresholds,dtype=float)@alpha==1)
        model.setObjective(absolute.sum()+1e-4*alpha.sum());model.optimize()
        diagnostic['lp_status']=int(model.Status)
        if model.SolCount:
            proof=recover_conditional_farkas(-alpha.X,-beta.X,matrix,thresholds,selected)
            if proof is None:
                proof,exact=recover_from_support(-alpha.X,-beta.X,matrix,thresholds,selected,seconds=2)
                diagnostic['exact_support']=exact
            if proof is not None:
                diagnostic.update(status='verified',seconds=time.monotonic()-began)
                return proof,diagnostic
    diagnostic.update(status='unknown',seconds=time.monotonic()-began)
    return None,diagnostic
