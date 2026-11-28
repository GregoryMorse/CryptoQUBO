"""Exact LP-dual tests for a routed coordinate trapped between grid points."""

import argparse
from fractions import Fraction
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.polish_upper_prime_zerofield import centered_rows
from scripts.probe_routed_leaf_separator import routed_columns, semantic_minimum
from scripts.quantize_routed_inverse_leaf import starting_case


def bound(lp, direction, active, rhs, F, eq, lo, hi):
    positive = np.maximum(0, -lp.ineqlin.marginals)
    signed = lp.eqlin.marginals
    mass = float(positive.sum()+np.abs(signed).sum())
    if not np.isfinite(mass):
        D, positive, signed = 1, np.zeros_like(positive), np.zeros_like(signed)
    else:
        D = int(min(10**8, 10**10/max(1, mass)))
        if not D:
            D, positive, signed = 1, np.zeros_like(positive), np.zeros_like(signed)
    lam = np.rint(positive*D).astype(np.int64)
    mu = np.rint(signed*D).astype(np.int64)
    residual = D*direction-lam@F-mu@eq
    numerator = int(lam@rhs + residual@np.where(residual >= 0, lo, hi))
    return dict(direction=direction.tolist(), denominator=D, exact_lower_numerator=numerator,
                positive_rows=[(int(w), int(a)) for w, a in zip(active, lam) if a],
                equality_rows=[(i, int(a)) for i, a in enumerate(mu) if a], residual=residual.tolist())


def run(source, route, seconds, count, denominator):
    axes, leaf, zeros, D0, cap = starting_case(source, route)
    n = leaf["variables"]
    scale, lo, hi = routed_columns(n, axes, cap)
    lo, hi = lo*denominator, hi*denominator
    Z = features(zeros, n)[1]
    field = centered_rows(n).astype(np.int64)
    q0 = np.asarray(leaf["coefficients"], dtype=np.int64)
    use_field = not np.any(field@q0)
    eq = (np.vstack((Z, field)) if use_field else Z)*scale
    oracle = GrayHalfCubeOracle(dict(leaf, width=n))
    rows, _ = oracle.scan(q0.astype(float)/(2.5*D0), batch=2048)
    active = set(rows) | {w^(1<<i) for w in zeros for i in range(n)}
    centre = q0.astype(float)*denominator/(D0*scale)
    order = sorted(range(len(scale)-1), key=lambda i: (-abs(centre[i]-round(centre[i])), i))
    out = dict(source=source.as_posix(), source_sha256=digest(source), modulus=leaf["modulus"],
               route=axes, cap=cap, numerator_grid_denominator=denominator, lower=lo.tolist(),
               upper=hi.tolist(), fixed_zero_words=zeros, zero_field=use_field, attempted=[],
               certificate=None, scope="Even-view route, fixed affine chart and required witnesses.")
    stop = time.monotonic()+seconds
    for i in order[:count]:
        bounds = []
        for sign in (1, -1):
            if stop-time.monotonic() < .25:
                break
            direction = np.zeros(len(scale), dtype=np.int64)
            direction[i] = sign
            for _ in range(3):
                words = np.asarray(sorted(active), dtype=np.uint64)
                F = features(words, n)[1]*scale
                rhs = semantic_minimum(leaf, words).astype(np.int64)*denominator
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", OptimizeWarning)
                    lp = linprog(direction, A_ub=-F, b_ub=-rhs, A_eq=eq, b_eq=np.zeros(len(eq)),
                                 bounds=list(zip(lo, hi)), method="highs",
                                 options={"threads":1, "time_limit":max(.1, min(2., stop-time.monotonic()))})
                if lp.status != 0:
                    break
                bad, _ = oracle.scan(lp.x*scale/denominator, deadline=stop, batch=256)
                more = set(bad or ())-active
                if not more:
                    break
                active.update(more)
            if lp.status == 0:
                bounds.append(bound(lp, direction, words, rhs, F, eq, lo, hi))
        if len(bounds) != 2:
            continue
        low, high = (Fraction(sign*b["exact_lower_numerator"], b["denominator"])
                     for b, sign in zip(bounds, (1, -1)))
        out["attempted"].append(dict(coordinate=i, exact_interval=[str(low), str(high)]))
        if -((-low.numerator)//low.denominator) > high.numerator//high.denominator:
            out["certificate"] = dict(coordinate=i, exact_interval=[str(low), str(high)], dual_proofs=bounds)
            break
    out["status"] = "grid_excluded" if out["certificate"] is not None else "no_interval_certificate"
    print(out["status"], out["attempted"][-1] if out["attempted"] else None, flush=True)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--route", nargs="+", type=int, required=True)
    p.add_argument("--count", type=int, choices=range(1, 65), default=24)
    p.add_argument("--seconds", type=int, choices=range(1, 81), default=32)
    p.add_argument("--denominator", type=int, choices=(1,2,4,8,16), default=1)
    a = p.parse_args()
    if a.output.exists():
        p.error("fresh output required")
    atomic_json(a.output, run(a.source, a.route, a.seconds, a.count, a.denominator))


if __name__ == "__main__":
    main()
