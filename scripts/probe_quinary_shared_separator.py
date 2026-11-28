"""Check fixed arithmetic readouts, with exact rational LP evidence where available."""

import argparse
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import math
import sys
import time
import warnings

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_quinary_shared_readout import DIGITS
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector


def integerize(vector, max_denominator=10000):
    q = [Fraction(float(x)).limit_denominator(max_denominator) for x in vector]
    den = math.lcm(*(x.denominator for x in q))
    out = [int(den*x) for x in q]
    g = math.gcd(*out)
    return [k // max(1, g) for k in out]


def chart(point):
    def digit(x):
        return (int(abs(x) == 1), int(abs(x) == 2), int(x == -1), int(x == -2))

    weights, functions = point["weights"], point["input_functions"]
    n = 12+len(weights)
    edges = tuple(combinations(range(n), 2))
    rows, rhs, groups = [], [], []
    for ids in product(range(5), repeat=3):
        u, v, w = (DIGITS[i] for i in ids)
        z = (2*u*(v+5*w)-sum(f[i] for f, i in zip(functions, ids))) % 25
        ok = []
        for code in product((0, 1), repeat=len(weights)):
            bits = (*digit(u), *digit(v), *digit(w), *code)
            wanted = sum(a*b for a, b in zip(code, weights)) % 25 == z
            if wanted:
                ok.append(len(rows))
            rows.append((*bits, *(bits[i]*bits[j] for i, j in edges), 1))
            rhs.append(int(not wanted))
        if not ok:
            raise ValueError("arithmetic chart has an uncovered operand")
        groups.append(ok)
    return n, np.array(rows, dtype=np.int64), np.array(rhs, dtype=np.int64), groups


def dual_certificate(a, b, eq, seconds, *, threads=None):
    """Prove Aq >= b, eq*q=0 infeasible over reals using exact integers."""
    rows, cols = a.shape
    system = np.vstack((np.concatenate((a.T, eq.T, -eq.T), axis=1),
                        np.r_[b, np.zeros(2*len(eq))]))
    # Least L1 gives a numerically cleaner, sparse dual with signed
    # equality multipliers represented as a positive and negative part.
    options = {"time_limit":seconds}
    if threads is not None:
        options["threads"] = threads
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected.*")
        numerical = linprog(np.ones(system.shape[1]), A_eq=system,
                            b_eq=np.r_[np.zeros(cols), 1],
                            bounds=(0, None), options=options, method="highs")
    if not numerical.success:
        return None
    def exact(y):
        support = [(i, v) for i, v in enumerate(y) if v]
        if any(v < 0 for _, v in support):
            return None
        rhs = sum(v*int(system[-1, i]) for i, v in support)
        if rhs <= 0 or any(sum(v*int(system[j, i]) for i, v in support) for j in range(cols)):
            return None
        signed = [y[rows+j]-y[rows+len(eq)+j] for j in range(len(eq))]
        return dict(status="exact_rational_infeasibility", positive_rhs=rhs,
                    inequality_weights=[[i, v] for i, v in support if i < rows],
                    equality_weights=[[i, v] for i, v in enumerate(signed) if v])

    result = exact(integerize(numerical.x))
    if result:
        return result
    active = np.flatnonzero(numerical.x > 1e-9)
    if not 0 < len(active) <= cols+1:
        return None
    from sympy import Matrix
    try:
        raw, parameters = Matrix(system[:, active].astype(np.int64).tolist()).gauss_jordan_solve(
            Matrix([0]*cols+[1]))
    except ValueError:
        return None
    raw = raw.subs(dict.fromkeys(parameters, 0))
    common = math.lcm(*(int(v.q) for v in raw))
    full = [0]*system.shape[1]
    for i, v in zip(active, raw):
        full[i] = int(v*common)
    return exact(full)


def guarded_polynomial(q, n):
    """Lift a signed-digit-domain separator to all Boolean input words."""
    if sum(map(abs, q)) >= 2**40:
        raise ValueError("unsafe integer magnitude for finite guard audit")
    c, h, pairs = _zero_auxiliary_terms(q, n)
    words = np.arange(1 << n, dtype=np.uint32)
    bits = [((words >> i) & 1).astype(np.int64) for i in range(n)]
    energy = np.full(len(words), c, dtype=np.int64)
    for x, w in zip(bits, h):
        if w:
            energy += w*x
    for (i, j), w in pairs.items():
        if w:
            energy += w*bits[i]*bits[j]
    violation = np.zeros(len(words), dtype=np.int64)
    for i in (0, 4, 8):
        a, b, s, t = bits[i:i+4]
        violation += a*b + s*(1-a) + t*(1-b)
    bad = violation > 0
    strength = max(0, int(((violation[bad]-energy[bad])//violation[bad]).max()))
    if np.any(energy[bad]+strength*violation[bad] < 1):
        raise AssertionError("domain strength did not exclude invalid signed digits")
    for i in (0, 4, 8):
        pairs[i, i+1] += strength
        pairs[i, i+2] -= strength
        pairs[i+1, i+3] -= strength
        h[i+2] += strength
        h[i+3] += strength
    native = _zero_auxiliary_vector(c, h, pairs)
    return native, strength


def run(point, seconds):
    n, a, b, groups = chart(point)
    forced = [g[0] for g in groups if len(g) == 1]
    row = dict(forced_singletons=len(forced), multiplicities=[len(g) for g in groups],
               sections=math.prod(len(g) for g in groups),
               tried=0, a_size=list(a.shape))
    stop = time.monotonic() + seconds

    def solve(z):
        left = max(.05, stop-time.monotonic())
        return linprog(np.zeros(a.shape[1]), A_ub=-a, b_ub=-b,
                       A_eq=a[list(z)], b_eq=np.zeros(len(z)),
                       bounds=(None, None), options={"time_limit": left}, method="highs")

    relaxation = solve(forced)
    row["forced_status"] = int(relaxation.status)
    if relaxation.status == 2:
        certificate = dual_certificate(a, b, a[forced], max(.05, stop-time.monotonic()))
        row.update(status="forced_rows_infeasible", dual=certificate, forced_rows=forced)
        return row
    if not relaxation.success:
        row["status"] = "relaxation_unresolved"
        return row

    best = None
    # Prefer a single exact solution; no exponential array of sections.
    from itertools import chain
    for zeros in chain(([i for g in groups for i in g],), product(*groups)):
        if time.monotonic() >= stop:
            row["status"] = "bounded_timeout"
            break
        trial = solve(zeros)
        row["tried"] += 1
        if not trial.success:
            continue
        q = integerize(trial.x)
        if sum(map(abs, q)) >= 2**40:
            continue
        e = a @ np.array(q, dtype=np.int64)
        if np.any(e < b) or any(min(e[g]) != 0 for g in groups):
            continue
        native, strength = guarded_polynomial(q, n)
        peak = max(map(abs, native))
        if best is None or peak < best["max_q"]:
            best = dict(coefficients=native, max_q=peak, domain_strength=strength)
            if peak <= 16:
                break
    else:
        row["status"] = "sections_tried"
    if best is not None:
        row.update(status="integer_separator_verified", result=best)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--seconds", type=int, choices=range(1, 16), default=4)
    args = p.parse_args()
    if args.output.exists():
        p.error("fresh output required")
    source = json.loads(args.source.read_bytes())
    records = []
    for width in source["records"]:
        for idx, point in enumerate(width["solutions"]):
            row = run(point, args.seconds)
            row.update(source_index=idx, width=width["width"])
            records.append(row)
            print(idx, row["status"], row.get("dual", {}).get("status") if row.get("dual") else None,
                  row.get("result", {}).get("max_q"), flush=True)
            atomic_json(args.output, dict(source=args.source.as_posix(), records=records,
                                         scope="given fixed digit and decoder charts only"))


if __name__ == "__main__":
    main()
