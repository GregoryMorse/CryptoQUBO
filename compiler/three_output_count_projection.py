"""Heuristic three-output count synthesis with exact full-care admission.

The universal nonnegative root is P(S-2u-4v-8w), P(t)=t(t-1)/2.
For integer S in 0..15 it has a unique output code. The desired signal
is u XOR v XOR w, NOT one threshold or a two-output even band. Numerical
moment/projection failures prove nothing; every positive is integer-replayed.
"""
from itertools import combinations
import time
import numpy as np
from compiler.current_care_technology import pack


def intervals(H):
    H = np.asarray(H, dtype=np.int64)
    if H.ndim != 1 or not len(H) or np.any((H != 0) & (H != 1)):
        raise ValueError('Boolean labels required')
    lower = np.asarray([[0, 6, 10], [2, 8, 14]], dtype=np.int64)[H]
    upper = np.asarray([[1, 7, 13], [5, 9, 15]], dtype=np.int64)[H]
    return lower, upper


def parity(S):
    S = np.asarray(S, dtype=np.int64)
    return ((S >> 1) ^ (S >> 2) ^ (S >> 3)) & 1


def moment_directions(B, H, *, maximum=12, iterations=48):
    """Whitened cubic-contrast ascent; signs and coefficients are only seeds."""
    B = np.asarray(B, dtype=np.int64)
    H = np.asarray(H, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= len(B) <= 8192 or not 3 <= B.shape[1] <= 40
            or H.shape != (len(B),) or np.any((B != 0) & (B != 1))
            or np.any((H != 0) & (H != 1)) or not 1 <= maximum <= 16
            or not 1 <= iterations <= 64):
        raise ValueError('bounded literal chart and cubic seed budget required')
    rows, n = B.shape
    X = 2 * B - 1
    G = X.T @ X / rows
    eigenvalues = np.linalg.eigvalsh(G)
    if eigenvalues[0] <= eigenvalues[-1] * 1e-11:
        return dict(status='numerically_singular_metric_NOT_infeasibility', directions=[])
    inverse = np.linalg.inv(G)
    y = 1 - 2 * H
    mean = (y @ X) / rows
    cols = list(map(pack, B.T))
    target = pack(H)
    triples, values = [], []
    for t in combinations(range(n), 3):
        truth = target ^ cols[t[0]] ^ cols[t[1]] ^ cols[t[2]]
        value = -(rows - 2 * truth.bit_count()) / rows
        if value:
            triples.append(t)
            values.append(value)
    indices = np.asarray(triples, dtype=np.int64).reshape((-1, 3))
    values = np.asarray(values)
    def normalize(w):
        scale = float(w @ G @ w)
        return w / np.sqrt(scale) if scale > 1e-16 else None
    def contrast(w):
        return float(3 * (w @ w) * (mean @ w) - 2 * (mean @ (w**3))
                     + 6 * np.sum(values * np.prod(w[indices], axis=1)))
    common = set(triples[0]) if triples else set()
    for triple in triples:
        common.intersection_update(triple)
    seeds = []
    if np.max(np.abs(mean)) > 1e-12:
        seeds.append(('whitened_first_moment', inverse @ mean))
    if len(common) == 2:
        pair = sorted(common)
        aggregate = np.zeros(n)
        for triple, value in zip(triples, values):
            aggregate[next(i for i in triple if i not in common)] = value
        span = [inverse[:, pair[0]], inverse[:, pair[1]], inverse @ aggregate]
        for bits in range(1, 8):
            seeds.append(('common_pair_covariance_metric',
                          sum((span[j] * (1 if bits >> j & 1 else -1) for j in range(3)), np.zeros(n))))
        seeds.append(('unwhitened_star_initialization', aggregate))
    if triples:
        for index in np.argsort(np.abs(values))[::-1][:4]:
            e = np.zeros(n)
            e[indices[index]] = 1
            seeds.append(('large_cubic_edge', inverse @ e))
    # Bounded deterministic restarts for native controls without a common pair.
    rng = np.random.default_rng(2252)
    for _ in range(8):
        seeds.append(('fixed_seed_covariance_restart', inverse @ rng.choice((-1., 1.), n)))
    results = []
    seen = set()
    for name, initial in seeds:
        w = normalize(initial)
        if w is None:
            continue
        for _ in range(iterations):
            grad = 6 * w * (mean @ w) + 3 * (w @ w) * mean - 6 * mean * w**2
            if len(indices):
                for j in range(3):
                    np.add.at(grad, indices[:, j],
                              6 * values * w[indices[:, (j + 1) % 3]] * w[indices[:, (j + 2) % 3]])
            update = normalize(inverse @ grad)
            if update is None:
                break
            if update @ G @ w < 0:
                update = -update
            merged = normalize(.5 * (w + update))
            if merged is None:
                break
            if np.max(np.abs(merged - w)) < 1e-9:
                w = merged
                break
            w = merged
        if w[np.argmax(np.abs(w))] < 0:
            w = -w
        key = tuple(np.round(w / np.max(np.abs(w)), 5))
        if key in seen:
            continue
        seen.add(key)
        results.append(dict(source=name, theta=list(map(float, w)), cubic_contrast=contrast(w)))
    results.sort(key=lambda d: abs(d['cubic_contrast']), reverse=True)
    return dict(status='whitened_cubic_directions_NOT_feasibility',
                nonzero_cubic_moments=len(triples), common_coordinates=sorted(common),
                largest_absolute_first_moment=float(np.max(np.abs(mean))), directions=results[:maximum])


def project(problem, H, seed, *, seconds=.5, iterations=300):
    H = np.asarray(H, dtype=np.int64)
    z = np.asarray(seed, dtype=float).copy()
    A, Q = problem['A'], problem['Q']
    if (H.shape != (len(A),) or z.shape != H.shape or not np.all(np.isfinite(z))
            or not .05 <= seconds <= 2 or not 1 <= iterations <= 1000):
        raise ValueError('bounded finite three-output projection seed required')
    lo, hi = intervals(H)
    best_score = (float('inf'), float('inf'))
    best = None
    started = time.monotonic()
    def domain(values):
        clipped = np.maximum(lo, np.minimum(hi, values[:, None]))
        distance = np.abs(clipped - values[:, None])
        branch = np.argmin(distance, axis=1)
        return clipped[np.arange(len(A)), branch], branch, distance[np.arange(len(A)), branch]
    for used in range(1, iterations + 1):
        affine = Q @ (Q.T @ z)
        _values, branch, distance = domain(affine)
        score = float(distance.max()), float(distance.mean())
        if score < best_score:
            best_score = score
            best = affine.copy(), branch.copy()
        if score[0] <= 1e-7 or time.monotonic() - started >= seconds:
            break
        reflected, _b, _d = domain(2 * affine - z)
        z += reflected - affine
        if not np.all(np.isfinite(z)) or np.max(np.abs(z)) > 1e7:
            break
    values, branch = best
    coefficients = np.linalg.solve(problem['R'], Q.T @ values)
    return dict(status='continuous_three_output_seed_NOT_integer_feasibility', branches=branch,
                coefficients=list(map(float, coefficients)), best_max_interval_distance=best_score[0],
                best_mean_interval_distance=best_score[1], continuous_fit_found=best_score[0] <= 1e-7,
                iterations=used, seconds=time.monotonic() - started)


def fit(problem, H, branches, *, environment=None, seconds=1):
    from scipy.optimize import linprog
    A, N, C = (problem[k] for k in ('A', 'numerator', 'C'))
    H = np.asarray(H, dtype=np.int64)
    branches = np.asarray(branches, dtype=np.int64)
    if (problem['denominator'] != 1 or not 1 <= len(A) <= 8192 or not 2 <= A.shape[1] <= 41
            or H.shape != (len(A),) or branches.shape != H.shape
            or np.any((branches < 0) | (branches > 2)) or not .1 <= seconds <= 2):
        raise ValueError('bounded unimodular minor and three-output interval assignment required')
    lo, hi = intervals(H)
    lower, upper = lo[np.arange(len(A)), branches], hi[np.arange(len(A)), branches]
    report = dict(status='three_output_fixed_interval_unknown_NOT_global_exclusion', form=None,
                  physical_output_cost=3, weights=[2, 4, 8], arbitrary_coefficient_cap_used=False)
    started = time.monotonic()
    d = A.shape[1]
    def accept(values):
        values = np.asarray(values, dtype=np.int64)
        if values.shape != (d,) or np.any((values < 0) | (values > 15)):
            return False
        form = N @ values
        S = A @ form
        if (np.any((S < lower) | (S > upper)) or not np.array_equal(parity(S), H)):
            return False
        report.update(status='exact_full_care_three_output_count', form=list(map(int, form)),
                      full_integer_range_and_signal_verified=True, unique_binary_output_codes_verified=True)
        return True
    lp = linprog(np.zeros(d), A_ub=np.vstack((C, -C)), b_ub=np.concatenate((upper, -lower)),
                 bounds=(0, 15), method='highs', options={'threads': 1, 'time_limit': min(.25, seconds / 2)})
    report['LP_status'] = int(lp.status)
    if lp.success and accept(np.rint(lp.x)):
        report['backend'] = 'rounded_minor_LP'
    elif lp.status == 2:
        report['status'] = 'native_fixed_interval_LP_screen_NOT_global_exclusion'
    elif environment is not None and seconds - (time.monotonic() - started) >= .05:
        import gurobipy as gp
        with gp.Model('three_output_fixed_intervals', env=environment) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.SoftMemLimit = .5
            model.Params.TimeLimit = seconds - (time.monotonic() - started)
            model.Params.SolutionLimit = 1
            x = model.addMVar(d, lb=0, ub=15, vtype=gp.GRB.INTEGER)
            model.addMConstr(C, x, gp.GRB.GREATER_EQUAL, lower)
            model.addMConstr(C, x, gp.GRB.LESS_EQUAL, upper)
            model.setObjective(0)
            model.optimize()
            report.update(solver_status=int(model.Status), solutions=int(model.SolCount))
            if model.SolCount:
                if not accept(np.rint(x.X)):
                    raise ValueError('integer three-output positive lost full-care replay')
                report['backend'] = 'minor_integer_MIP'
    report['seconds'] = time.monotonic() - started
    return report
