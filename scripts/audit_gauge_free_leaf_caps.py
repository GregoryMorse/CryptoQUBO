"""Gauge-independent pair-coefficient bounds for complement-invariant charts."""

import argparse
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf, inverse_leaf_fingerprint
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_routed_leaf_separator import exact_route_gap_bound, semantic_minimum


def cut_features(n, words):
    x, y = (np.asarray(t, dtype=np.uint64) for t in zip(*combinations(range(n), 2)))
    words = np.asarray(words, dtype=np.uint64)[:, None]
    return (((words >> x) ^ (words >> y)) & 1).astype(np.int8)


def model_from_cut(n, a):
    h = np.zeros(n)
    for (i, j), v in zip(combinations(range(n), 2), a):
        h[i] += v/2
        h[j] += v/2
    return np.r_[h, -a, 0]


def verify_bound(source, report):
    """Replay the dual directly from integer bit tests, without the LP."""
    n, m = source["variables"], source["modulus"]
    if (inverse_leaf_fingerprint(source) != report["parent_fingerprint"] or
            any((2*source[s+"_offset"]+sum(source[s+"_weights"]))%m for s in ("left", "right"))):
        raise ValueError("source changed or complement invariance lost")
    g = report["gauge_for_audit"]
    zeros = {w^g for w in source["verification"]["all_zero_words"]}
    if 0 not in zeros or {w^((1<<n)-1) for w in zeros} != zeros:
        raise ValueError("witness complement pairs or zero gauge lost")
    chart = complement_shared_leaf(source, g)
    proof = report["certificate"]
    pairs = tuple(combinations(range(n),2))
    R = [0]*len(pairs)
    mass = 0
    for kind, rows in (("row", proof["row_multipliers"]), ("zero", proof["zero_multipliers"])):
        for w, a in rows:
            if (type(w) is not int or not 0 <= w < 1<<n or type(a) is not int
                    or (kind=="row" and a < 0) or (kind=="zero" and w not in zeros)):
                raise ValueError("invalid dual row")
            for j, (i,k) in enumerate(pairs):
                R[j] += a*((w>>i ^ w>>k)&1)
            if kind=="row":
                L,Y = ((chart[s+"_offset"]+sum(x*(w>>i&1) for i,x in enumerate(chart[s+"_weights"])))%m
                       for s in ("left", "right"))
                mass += 2*a*(L*Y%m!=1)
    upper = sum(map(abs,R))
    if (upper <= 0 or mass <= 0 or R != proof["residual"] or upper != proof["gap_upper_numerator"]
            or mass != proof["gap_upper_denominator"] or proof["field_multipliers"]):
        raise ValueError("dual algebra did not replay")
    return Fraction(mass, upper)


def run(source, seconds):
    n, m = source["variables"], source["modulus"]
    mask = (1 << n)-1
    zeros = set(source["verification"]["all_zero_words"])
    if (any((2*source[s+"_offset"]+sum(source[s+"_weights"]))%m for s in ("left", "right"))
            or {mask^w for w in zeros} != zeros):
        return dict(status="complement_invariance_not_certified", modulus=m, variables=n)
    gauge = min(zeros)
    chart = complement_shared_leaf(source, gauge)
    Zwords = sorted(w^gauge for w in zeros)
    chart["variables"] = n
    Aeq = cut_features(n, Zwords)
    oracle = GrayHalfCubeOracle(dict(chart, width=n))
    active = {min(w,w^mask) for w in {*(w^gauge^(1<<i) for w in zeros for i in range(n)),
               *map(int, np.random.default_rng(m).choice(1<<n, size=min(256,1<<n), replace=False))}}
    active -= set(Zwords)
    c = Aeq.shape[1]
    deadline = time.monotonic()+seconds
    report = dict(modulus=m, variables=n, gauge_for_audit=gauge, num_fixed_zero_words=len(zeros),
                  parent_fingerprint=inverse_leaf_fingerprint(source), trials=[])
    best = None
    for _ in range(20):
        if time.monotonic() >= deadline:
            break
        words = np.asarray(sorted(active), dtype=np.uint64)
        F = cut_features(n, words)
        rhs = 2*semantic_minimum(chart, words).astype(np.int64)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            lp = linprog(np.r_[np.zeros(c), -1.], A_ub=np.c_[-F, rhs], b_ub=np.zeros(len(words)),
                         A_eq=np.c_[Aeq, np.zeros(len(Aeq))], b_eq=np.zeros(len(Aeq)),
                         bounds=[(-1,1)]*c+[(0,32)], method="highs",
                         options={"threads":1, "time_limit":max(.05,min(4, deadline-time.monotonic()))})
        if lp.status != 0 or lp.x[-1] <= 0:
            break
        g = float(lp.x[-1])
        proof = exact_route_gap_bound(lp, words, F, rhs, Zwords, Aeq, -np.ones(c,dtype=np.int64), np.ones(c,dtype=np.int64))
        if proof is not None and proof["gap_upper_numerator"] > 0:
            val = Fraction(proof["gap_upper_denominator"], proof["gap_upper_numerator"])
            if best is None or val > best:
                best = val
                report["certificate"] = proof
        bad, audit = oracle.scan(model_from_cut(n,lp.x[:-1])/g, batch=256, deadline=deadline)
        report["trials"].append(dict(active=len(words), numeric_gap_per_cap=g, status=audit["status"]))
        if not bad:
            break
        fresh = {min(w,w^mask) for w in bad}-active
        if not fresh:
            break
        active |= fresh
    if best is not None:
        report.update(status="exact_pair_cap_lower_bound", unit_gap_minimum_pair_cap_lower_bound=str(best),
                      integer_pair_cap_at_least=-((-best.numerator)//best.denominator))
        if verify_bound(source, report) != best:
            raise AssertionError("integer replay disagreed with the lower bound")
    else:
        report["status"] = "no_exact_certificate"
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--moduli", type=int, nargs="+", default=(43, 53, 59, 61, 67))
    p.add_argument("--seconds", type=int, choices=range(1,61), default=20)
    a = p.parse_args()
    if a.output.exists() or len(a.moduli) > 8 or any(m not in (41,43,47,53,59,61,67) for m in a.moduli):
        p.error("fresh receipt and bounded prime list required")
    stamp = digest(SHARED_CATALOG)
    rows = []
    for m in a.moduli:
        row = run(compile_shared_inverse_leaf(m), a.seconds)
        rows.append(row)
        print(m, row["status"], row.get("integer_pair_cap_at_least"), flush=True)
    if digest(SHARED_CATALOG) != stamp:
        raise ValueError("source catalog changed")
    atomic_json(a.output, dict(source_sha256=stamp, records=rows,
        scope="All Boolean gauges and real quadratic polynomials, with the same affine chart and complete fixed required-zero set. Free diagonals and constant permitted."))


if __name__ == "__main__":
    main()
