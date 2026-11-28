"""Rational lower certificates for signed-direction L1 repair mass."""
from math import gcd
import numpy as np


def construct(rows, slack, numeric_dual, scale=10**6):
    A, s = np.asarray(rows, dtype=np.int64), np.asarray(slack, dtype=np.int64)
    dual = np.asarray(numeric_dual, dtype=float)
    if (A.ndim != 2 or s.shape != (len(A),) or dual.shape != s.shape
            or not np.all(np.isfinite(dual)) or np.min(dual, initial=0) < -1e-7
            or np.max(np.abs(dual), initial=0) > 10**6):
        raise ValueError('nonnegative bounded dual multipliers required')
    numerator = np.rint(np.maximum(0, dual) * scale).astype(np.int64)
    total = sum(map(abs, map(int, numerator)))
    if max(int(np.max(np.abs(A), initial=0)), int(np.max(np.abs(s), initial=0))) * total >= 2**62:
        raise ValueError('dual integer replay envelope exceeded')
    image = A.T @ numerator
    denominator = max(scale, int(np.max(np.abs(image), initial=0)))
    objective = -int(s @ numerator)
    common = denominator
    for v in numerator:
        common = gcd(common, int(v))
    numerator //= common
    denominator //= common
    objective //= common
    return dict(denominator=denominator, weights=[[i, int(v)] for i, v in enumerate(numerator) if v],
                objective_numerator=objective, exact_dual_constraint='abs(A.T * weights) <= denominator',
                integer_move_mass_lower_bound=max(0, (objective + denominator - 1) // denominator))


def verify(rows, slack, proof):
    """Python-integer replay, independent of the numerical solver/rounding."""
    A = np.asarray(rows)
    s = np.asarray(slack)
    denominator = proof['denominator']
    if type(denominator) is not int or denominator <= 0:
        raise ValueError('positive exact denominator required')
    combined = [0] * A.shape[1]
    objective = 0
    used = set()
    for row, value in proof['weights']:
        if type(row) is not int or type(value) is not int or value <= 0 or row in used or not 0 <= row < len(A):
            raise ValueError('invalid nonnegative sparse dual weight')
        used.add(row)
        objective -= int(s[row]) * value
        for j, entry in enumerate(A[row]):
            combined[j] += int(entry) * value
    if max(map(abs, combined), default=0) > denominator or objective != proof['objective_numerator']:
        raise ValueError('rational signed-direction dual inequality failed')
    lower = max(0, (objective + denominator - 1) // denominator)
    if lower != proof['integer_move_mass_lower_bound']:
        raise ValueError('incorrect integral mass lower bound')
    return dict(rational_lower_bound=[objective, denominator], integer_move_mass_lower_bound=lower,
                scope='Signed L1 mass in the explicit direction dictionary; NOT all charts or total variables.')


def integer_bounds(rows, slack, proof, mass_limit):
    """Exact reduced-cost fixing and cover cuts at an integer mass budget.

    For feasible y>=0, sum(y)>=L+sum(reduced_cost*y). Thus a mass
    limit K implies the exact residual budget below; no candidate in the
    stated finite mass family is discarded by these bounds or covers.
    """
    verify(rows, slack, proof)
    if type(mass_limit) is not int or not 1 <= mass_limit <= 8:
        raise ValueError('small exact integral mass limit required')
    A = np.asarray(rows)
    combined = [0] * A.shape[1]
    for row, weight in proof['weights']:
        for j, v in enumerate(A[row]):
            combined[j] += int(v) * weight
    denominator = proof['denominator']
    reduced = [denominator - v for v in combined] + [denominator + v for v in combined]
    budget = mass_limit * denominator - proof['objective_numerator']
    if budget < 0:
        return dict(excluded_by_lower_bound=True, mass_limit=mass_limit, residual_budget=budget)
    upper = [mass_limit if v == 0 else min(mass_limit, budget // v) for v in reduced]
    covers = []
    for count in range(1, mass_limit):
        indices = [j for j, v in enumerate(reduced) if upper[j] and v * (count + 1) > budget]
        if len(indices) > count:
            covers.append(dict(indices=indices, upper=count))
    return dict(mass_limit=mass_limit, residual_budget=budget,
                reduced_cost_numerators=reduced, variable_upper_bounds=upper,
                cover_cuts=covers, remaining_variables=sum(v > 0 for v in upper),
                exact_reduced_cost_pruning=True)
