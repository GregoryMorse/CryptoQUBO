"""Fit the top bit of a bounded integer-affine multi-output count.

For q=2**k, fix H=floor(S/q) and choose the lower minor values in0..q-1.
S lies in0..2q-1 on every care row. P(S-2z1-...-qzk) has k physical
outputs, not one. Fixed-H screens do NOT search arbitrary output phases.
"""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
import time
import numpy as np


def _data(problem, high, *, require_unimodular=True):
    A, N, D, C = (problem[k] for k in ('A', 'numerator', 'denominator', 'C'))
    H = np.asarray(high, dtype=np.int64)
    if ((require_unimodular and D != 1) or not 1 <= len(A) <= 8192 or not 2 <= A.shape[1] <= 41
            or H.shape != (len(A),) or np.any((H != 0) & (H != 1))
            or not np.any(H == 0) or not np.any(H == 1)):
        raise ValueError('nonconstant Boolean top on a bounded unimodular full-care chart required')
    return A, N, C, H


def count_from_separator(problem, high, coefficients):
    """Rationalize a candidate and independently replay the complete count."""
    A, _N, _C, H = _data(problem, high, require_unimodular=False)
    if len(coefficients) != A.shape[1] or not np.all(np.isfinite(coefficients)):
        raise ValueError('finite aligned candidate separator required')
    rational = [Fraction(float(v)).limit_denominator(1000000) for v in coefficients]
    D = lcm(*(v.denominator for v in rational))
    if D > 2**30:
        return None
    f = [int(v*D) for v in rational]; common = reduce(gcd, map(abs, f)) or 1
    f = [v//common for v in f]
    if sum(map(abs, f)) >= 2**40:
        return None
    values = A @ np.asarray(f, dtype=np.int64)
    if not np.all((2*H-1)*values > 0):
        return None
    lo, hi = int(values.min()), int(values.max())
    zero_max, one_min = int(values[H == 0].max()), int(values[H == 1].min())
    threshold = min(one_min, max(zero_max+1, (lo+hi+1)//2))
    needed = max(threshold-lo, hi-threshold+1)
    bits = max(1, (needed-1).bit_length()); q = 1 << bits
    form = f[:]; form[0] += q-threshold
    count = A @ np.asarray(form, dtype=np.int64)
    if np.any((count < 0) | (count >= 2*q)) or not np.array_equal(count//q, H):
        raise ValueError('exact separator-to-count construction failed full replay')
    return dict(status='exact_full_care_separator_and_count_upper_bound',
                separator_form=f, count_form=form, output_bits=bits,
                all_integer_count_values_and_top_labels_verified=True)


def strict_separator(problem, high, *, seconds=.5):
    """Screen fixed H by linear separability; exact replay every positive.

    A rational LP infeasibility is NOT independently certified here.
    The exact separator gives a constructive count upper bound, not an
    optimum, and is not itself a compact modular leaf certificate.
    """
    from scipy.optimize import linprog
    if not .05 <= seconds <= 3:
        raise ValueError('bounded literal-label screen required')
    A, _N, _C, H = _data(problem, high, require_unimodular=False); started = time.monotonic()
    lp = linprog(np.zeros(A.shape[1]), A_ub=-(2*H[:, None]-1)*A,
                 b_ub=-np.ones(len(A)), bounds=[(None, None)]*A.shape[1],
                 method='highs', options={'threads': 1, 'time_limit': seconds})
    report = dict(status='threshold_screen_unknown_NOT_infeasibility', LP_status=int(lp.status),
                  separator_form=None, count_form=None, output_bits=None,
                  arbitrary_output_phase_searched=False)
    if lp.success:
        exact = count_from_separator(problem, H, lp.x)
        if exact is not None:
            report.update(exact)
    elif lp.status == 2:
        report['status'] = 'native_threshold_LP_screen_NOT_exact_exclusion'
    report['seconds'] = time.monotonic()-started
    return report


def fit(problem, high, *, output_bits=2, environment=None, seconds=1):
    from scipy.optimize import linprog
    if type(output_bits) is not int or not 1 <= output_bits <= 6 or not .1 <= seconds <= 5:
        raise ValueError('one-to-six physical output count bits with bounded solve budget required')
    A, N, C, H = _data(problem, high); started = time.monotonic()
    q = 1 << output_bits; minor = H[problem['minor_rows']]
    offset = q*(C @ minor-H); d = A.shape[1]
    report = dict(status='prescribed_count_top_unknown_NOT_infeasibility', form=None,
        output_bits=output_bits, physical_output_cost=output_bits, lower_label_cap=q-1,
        arbitrary_coefficient_cap_used=False, arbitrary_output_phase_searched=False)
    def accept(labels):
        labels = np.asarray(labels, dtype=np.int64)
        if labels.shape != (d,) or np.any((labels < 0) | (labels >= q)):
            return False
        f = N @ (q*minor+labels); values = A @ f
        if np.any((values < 0) | (values >= 2*q)) or not np.array_equal(values//q, H):
            return False
        report.update(status='exact_full_care_integer_multioutput_count_top', form=list(map(int, f)),
            all_integer_count_values_and_top_labels_verified=True)
        return True
    lp = linprog(np.zeros(d), A_ub=np.vstack((C, -C)),
                 b_ub=np.concatenate((q-1-offset, offset)), bounds=(0, q-1),
                 method='highs', options={'threads': 1, 'time_limit': min(.3, seconds/2)})
    report['LP_status'] = int(lp.status)
    if lp.success and accept(np.rint(lp.x)):
        report['backend'] = 'rounded_minor_LP'
    elif lp.status == 2:
        report['status'] = 'native_count_slab_LP_screen_NOT_exact_exclusion'
    elif environment is not None and seconds-(time.monotonic()-started) >= .05:
        import gurobipy as gp
        with gp.Model('prescribed_multioutput_count_top', env=environment) as model:
            model.Params.OutputFlag = 0; model.Params.Threads = 1; model.Params.SoftMemLimit = .5
            model.Params.TimeLimit = seconds-(time.monotonic()-started); model.Params.SolutionLimit = 1
            u = model.addMVar(d, lb=0, ub=q-1, vtype=gp.GRB.INTEGER)
            model.addMConstr(C, u, gp.GRB.GREATER_EQUAL, -offset)
            model.addMConstr(C, u, gp.GRB.LESS_EQUAL, q-1-offset)
            model.setObjective(0); model.optimize()
            report.update(solver_status=int(model.Status), solutions=int(model.SolCount))
            if model.SolCount:
                if not accept(np.rint(u.X)):
                    raise ValueError('multi-output count positive failed independent integer replay')
                report['backend'] = 'direct_minor_integer_MIP'
    report['seconds'] = time.monotonic()-started
    return report
