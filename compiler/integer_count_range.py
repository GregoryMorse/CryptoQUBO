"""Recognize an integer-affine count in[0,3] from its coefficient parities.

Use values on an exact invertible affine minor as the bounded unknowns.
This avoids an arbitrary coefficient cap: every valid count is represented
by minor values in{0,1,2,3}. Non-unimodular minors are allowed, with explicit
integer-divisibility constraints. All positives are integer-replayed on
the complete supplied care; completeness of that care is the caller's duty.
"""
import math
import time
import numpy as np
from compiler.quaternary_carry_fit import data


def prepare(B):
    A, _ = data(B, np.zeros(len(B), dtype=np.int64))
    return _prepare_affine(A)


def _prepare_affine(A):
    """Shared exact-minor kernel; callers retain their own care-size guards."""
    from sympy import Matrix
    from scripts.expand_rank_aligned_root_pool import independent_rows
    if (A.ndim != 2 or A.dtype != np.int64 or not 1 <= len(A) <= 16384
            or not 2 <= A.shape[1] <= 49 or np.any(A[:, 0] != 1)
            or np.any((A[:, 1:] != 0) & (A[:, 1:] != 1))):
        raise ValueError('bounded literal affine matrix required by exact-minor kernel')
    # Retain the existing4096-row selector guard, carrying an independent
    # basis between bounded chunks. A prefix alone can miss the free high
    # orbit bit, which is zero throughout the first half of a sorted chart.
    chosen = ()
    cursor = 0
    while len(chosen) < A.shape[1] and cursor < len(A):
        take = min(4096-len(chosen), len(A)-cursor)
        indices = [*chosen, *range(cursor, cursor+take)]
        chosen = tuple(indices[i] for i in independent_rows(A[indices]))
        cursor += take
    if len(chosen) != A.shape[1]:
        raise ValueError('full-rank exact minor not found in guarded streaming selector')
    minor = A[list(chosen)]
    inverse = Matrix(minor.tolist()).inv()
    D = math.lcm(*(int(v.q) for v in inverse))
    numerator = np.asarray([[int(v*D) for v in inverse.row(i)] for i in range(A.shape[1])], dtype=np.int64)
    if (D >= 2**30 or max(map(abs, map(int, numerator.flat)))*A.shape[1]*3 >= 2**48
            or not np.array_equal(numerator@minor, D*np.eye(A.shape[1], dtype=np.int64))):
        raise ValueError('unsafe or incorrect exact inverse minor')
    C = A@numerator
    return dict(A=A, minor_rows=list(chosen), numerator=numerator, denominator=D, C=C)


def verify(problem, parity, form):
    A = problem['A']
    if (len(form) != A.shape[1] or len(parity) != A.shape[1]-1
            or any(type(v) is not int for v in form)
            or any(v not in (0, 1) for v in parity)
            or sum(map(abs, form)) >= 2**40):
        raise ValueError('bounded aligned exact count form/parity required')
    values = A@np.asarray(form, dtype=np.int64)
    return bool(np.all((values >= 0) & (values <= 3))
                and all(v % 2 == a for v, a in zip(form[1:], parity)))


def fit(problem, parity, environment, *, seconds=2, binary_fast_path=True):
    A, N, D, C = (problem[k] for k in ('A', 'numerator', 'denominator', 'C'))
    if not .05 <= seconds <= 8 or len(parity) != A.shape[1]-1 or any(v not in (0, 1) for v in parity):
        raise ValueError('finite parity-labelled range problem required')
    started = time.monotonic()
    accelerated = None
    if binary_fast_path and D == 1 and seconds >= .4:
        from compiler.binary_minor_count_range import solve
        accelerated = solve(problem, parity, seconds=min(1, seconds/2))
        accelerated['binary_minor_fast_path'] = True
        if accelerated['form'] is not None or accelerated['status'] == 'exact_THIS_parity_count_range_excluded':
            return accelerated
        # A small eager budget can expire while encoding all care rows.
        # The source-verified lazy model often closes the same36-bit minor
        # in a few violated-row rounds. Preserve the initial fast LP path.
        left = seconds-(time.monotonic()-started)
        if left >= .2:
            from compiler.lazy_binary_minor_range import solve as lazy_solve
            lazy = lazy_solve(problem, parity, seconds=min(1, left))
            lazy.update(binary_minor_fast_path=True, binary_minor_lazy_fallback=True,
                        eager_binary_minor_status=accelerated['status'])
            if lazy['form'] is not None or lazy['status'] == 'exact_THIS_parity_count_range_excluded':
                return lazy
            accelerated = lazy
    left = seconds-(time.monotonic()-started)
    if left < .05:
        return accelerated or dict(status='integer_count_range_budget_NOT_infeasibility',
                                   form=None, arbitrary_coefficient_cap_used=False)
    import gurobipy as gp
    report = dict(status='integer_count_range_unresolved_NOT_infeasibility', form=None,
                  arbitrary_coefficient_cap_used=False, minor_denominator=D)
    with gp.Model('minor_value_integer_count_range', env=environment) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = 1
        model.Params.TimeLimit = left
        model.Params.SoftMemLimit = .6
        model.Params.SolutionLimit = 1
        model.Params.MIPFocus = 1
        d = A.shape[1]
        b = model.addMVar(d, lb=0, ub=3, vtype=gp.GRB.INTEGER)
        bound = (3*np.abs(N[1:]).sum(axis=1)+D)//(2*D)+1
        wraps = model.addMVar(d-1, lb=-bound, ub=bound, vtype=gp.GRB.INTEGER)
        constant_bound = int(3*np.abs(N[0]).sum()//D+1)
        constant = model.addVar(lb=-constant_bound, ub=constant_bound, vtype=gp.GRB.INTEGER)
        model.addMConstr(C, b, gp.GRB.GREATER_EQUAL, np.zeros(len(C)))
        model.addMConstr(C, b, gp.GRB.LESS_EQUAL, np.full(len(C), 3*D))
        model.addConstr(N[1:]@b == D*np.asarray(parity)+2*D*wraps)
        model.addConstr(N[0]@b == D*constant)
        model.setObjective(0)
        model.optimize()
        report.update(solver_status=int(model.Status), seconds=float(model.Runtime), solutions=int(model.SolCount))
        if model.SolCount:
            values = np.rint(b.X).astype(np.int64)
            coefficients = N@values
            if np.any(coefficients % D):
                raise ValueError('integer range model lost minor divisibility')
            form = tuple(map(int, coefficients//D))
            if not verify(problem, parity, form):
                raise ValueError('integer count failed exact full-care replay')
            report.update(status='exact_full_care_integer_count', form=list(form))
    return report


def fit_prescribed_high_bit(problem, high, environment=None, *, seconds=1):
    """Choose the LOW bit freely while fixing a transported count's high bit.

    The source's entire count need not remain affine after recharting. With
    a unimodular minor,the only unknowns are Boolean low labels b on that
    minor: S=C*(2*high_minor+b). Enforce 2*high<=S<=2*high+1.
    LP is a screen/rounded-candidate generator,not a certified exclusion.
    """
    from scipy.optimize import linprog
    A, N, D, C = (problem[k] for k in ('A', 'numerator', 'denominator', 'C'))
    high = np.asarray(high, dtype=np.int64); started = time.monotonic()
    if (D != 1 or not .1 <= seconds <= 4 or high.shape != (len(A),)
            or len(A) > 8192 or A.shape[1] > 41 or np.any((high != 0) & (high != 1))):
        raise ValueError('bounded prescribed high bit on a unimodular complete-care chart required')
    minor = high[problem['minor_rows']]; h = 2*(C @ minor-high); d = A.shape[1]
    report = dict(status='prescribed_high_bit_count_unresolved_NOT_infeasibility', form=None,
                  coefficient_cap_used=False, binary_minor_unknowns=d)
    def accept(bits):
        bits = np.asarray(bits, dtype=np.int64)
        if bits.shape != (d,) or np.any((bits != 0) & (bits != 1)):
            return False
        f = N @ (2*minor+bits); values = A @ f
        if np.any((values < 0) | (values > 3)) or np.any(values//2 != high):
            return False
        report.update(status='exact_full_care_count_with_prescribed_high_bit', form=list(map(int, f)),
                      all_care_integer_range_and_prescribed_high_bit_verified=True)
        return True
    lp = linprog(np.zeros(d), A_ub=np.vstack((C, -C)), b_ub=np.concatenate((1-h, h)),
                 bounds=(0, 1), method='highs',
                 options={'threads': 1, 'time_limit': min(.3, seconds/2)})
    report['LP_status'] = int(lp.status)
    if lp.success and accept(np.rint(lp.x)):
        report['backend'] = 'rounded_binary_minor_LP'
    elif lp.status == 2:
        report['status'] = 'prescribed_high_bit_native_LP_screen_NOT_exact_exclusion'
    elif environment is not None and seconds-(time.monotonic()-started) >= .05:
        import gurobipy as gp
        with gp.Model('prescribed_high_bit_binary_minor', env=environment) as model:
            model.Params.OutputFlag = 0; model.Params.Threads = 1; model.Params.SoftMemLimit = .4
            model.Params.TimeLimit = seconds-(time.monotonic()-started); model.Params.SolutionLimit = 1
            b = model.addMVar(d, vtype=gp.GRB.BINARY)
            model.addMConstr(C, b, gp.GRB.GREATER_EQUAL, -h)
            model.addMConstr(C, b, gp.GRB.LESS_EQUAL, 1-h)
            model.setObjective(0); model.optimize()
            report.update(solver_status=int(model.Status), solutions=int(model.SolCount))
            if model.SolCount:
                if not accept(np.rint(b.X)):
                    raise ValueError('prescribed-high-bit MIP positive failed exact full-care replay')
                report['backend'] = 'direct_binary_minor_MIP'
    report['seconds'] = time.monotonic()-started
    return report
