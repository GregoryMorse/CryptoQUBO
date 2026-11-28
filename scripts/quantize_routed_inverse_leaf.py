"""Repair finite-grid coefficients inside a certified routed zero lattice."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.positive_radix_split import parallel_split
from compiler.positive_radix_split_certificate import verify as verify_split
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.polish_upper_prime_zerofield import centered_rows
from scripts.probe_routed_leaf_separator import lattice_basis, routed_columns, semantic_minimum


def grid_split(parent, axes, denominator):
    """Exact split at the numerator scale; one disagreement costs one unit."""
    child, stages = parallel_split(parent, axes)
    if denominator > 1:
        c, h, pairs = _zero_auxiliary_terms(child["coefficients"], child["variables"])
        for row in stages:
            a, b = row["axis"], row["duplicate"]
            h[a] += denominator-1
            h[b] += denominator-1
            pairs[a, b] -= 2*(denominator-1)
            row["disagreement_penalty"] += denominator-1
            row["guaranteed_disagreement_energy"] += denominator-1
        child["coefficients"] = _zero_auxiliary_vector(c, h, pairs)
    child.update(source_variables=parent["variables"], forced_coordinate_copies=len(axes),
                 positive_radix_split_stages=stages,
                 construction_type="finite_grid_routed_refit", positive_radix_split=dict(
                     parent=parent, parent_fingerprint=inverse_leaf_fingerprint(parent),
                     complement_word=0, axes=axes))
    return child


def weighted_qr(basis, A, target, rhs):
    # Give the first rounding step extra accuracy in directions that would
    # perturb currently tight energy inequalities or coefficient bounds.
    slack = np.maximum(A@target-rhs, 0)
    close = np.argsort(slack, kind="stable")[:160]
    rows = A[close] * (.8/(1+slack[close]))[:, None]
    Q, R = np.linalg.qr(np.column_stack((basis, basis@rows.T)).T, mode="reduced")
    return Q, R, rows


def nearest(qr, target, basis):
    Q, R, rows = qr
    path = Q.T@np.r_[target, rows@target]
    coefficients = np.zeros(len(basis), dtype=np.int64)
    for i in reversed(range(len(basis))):
        value = (path[i]-R[i, i+1:]@coefficients[i+1:])/R[i, i]
        if abs(value) > 10**7:
            raise ValueError("unstable lattice rounding proposal")
        coefficients[i] = round(value)
    return coefficients@basis


def repair(initial, A, rhs, moves, delta, rng, deadline, *, steps=180, pair_lookahead=False):
    """Local simultaneous exact violation lookahead over signed lattice moves."""
    q = initial.copy()
    d = rhs-A@q
    cost = lambda v: int(np.maximum(0, v)@np.maximum(0, v))
    best = cost(d)
    incumbent = q.copy()
    last = None
    pair_moves = 0
    for i in range(steps):
        if best == 0 or time.monotonic() >= deadline:
            break
        violations = np.maximum(0, d[:, None]-delta)
        costs = np.einsum("ij,ij->j", violations, violations, dtype=np.int64)
        order = np.argsort(costs, kind="stable")[:12]
        allowed = [int(k) for k in order if k != last] or order.tolist()
        k = allowed[0]
        current = cost(d)
        if costs[k] >= current and pair_lookahead and i % 4 == 0 and current <= 120:
            joint = current, None, None
            for a in allowed[:8]:
                if time.monotonic() >= deadline:
                    break
                offsets = np.maximum(0, (d-delta[:, a])[:, None]-delta)
                scores = np.einsum("ij,ij->j", offsets, offsets, dtype=np.int64)
                b = int(np.argmin(scores))
                if scores[b] < joint[0]:
                    joint = int(scores[b]), a, b
            if joint[1] is not None:
                val, a, b = joint
                q += moves[a]+moves[b]
                d -= delta[:, a]+delta[:, b]
                last = None
                pair_moves += 1
                if val < best:
                    best, incumbent = val, q.copy()
                continue
        if costs[k] >= current:
            k = int(rng.choice(allowed[:min(len(allowed), 6)]))
        d -= delta[:, k]
        q += moves[k]
        last = k ^ 1
        if costs[k] < best:
            best = int(costs[k])
            incumbent = q.copy()
        # Periodically break out of a repeatedly visited narrow valley.
        if i % 31 == 30 and best > 0:
            q = incumbent + moves[int(rng.integers(len(moves)))]
            d = rhs-A@q
            last = None
    return incumbent, best, pair_moves


def starting_case(path, route):
    data = json.loads(path.read_bytes())
    points = [(r["axes"], t["rational_route_certificate"]) for r in data["profiles"] for t in r["trials"]
              if "rational_route_certificate" in t and (route is None or r["axes"] == route)]
    if not points:
        raise ValueError("verified rational seed required for this route")
    axes, point = min(points, key=lambda a: Fraction(a[1]["peak_coefficient_numerator"], a[1]["coefficient_denominator"]))
    parent = point["child_numerator_model"]["positive_radix_split"]["parent"]
    if parent["variables"] > 18:
        raise ValueError("bounded parent cube required")
    old = point["parent_integer_audit"]["all_zero_words"]
    return tuple(axes), parent, old, point["coefficient_denominator"], data["cap"]


def search(source, output, grids, seconds, route, cap, rounded, pair_lookahead=False, push_interior=False):
    axes, parent, zeros, source_denominator, original_cap = starting_case(source, route)
    cap = cap or original_cap
    n = parent["variables"]
    scale, lo, hi = routed_columns(n, axes, cap, rounded=rounded)
    _, F = features(zeros, n)
    # Preserve zero physical fields when the rational seed has that property.
    field = centered_rows(n).astype(np.int64)
    old_q = np.asarray(parent["coefficients"], dtype=np.int64)
    field_free = not np.any(field@old_q)
    eq = (np.vstack((F, field)) if field_free else F)*scale
    basis = lattice_basis(eq)
    moves = np.stack((basis, -basis), axis=1).reshape(-1, basis.shape[1])
    oracle = GrayHalfCubeOracle(dict(parent, width=n))
    target = old_q.astype(float)/source_denominator/scale
    interior = 1.
    if push_interior:
        room = min((b/v for v, b in zip(target, np.where(target >= 0, hi, lo)) if abs(v) > 1e-8), default=1.)
        if room > 1.:
            interior = 1.+.6*(room-1.)
            target *= interior
    # Seed with exactly the rows nearest the decision boundary rather than
    # making the integer solver rediscover them from random cuts.
    base, _ = oracle.scan(target*scale/4, batch=1024)
    active = set(base) | {w^(1<<i) for w in zeros for i in range(n)}
    active -= set(zeros)
    rng = np.random.default_rng(53+parent["modulus"])
    deadline = time.monotonic()+seconds
    report = dict(status="running", source=source.as_posix(), source_sha256=digest(source),
                  modulus=parent["modulus"], axes=axes, cap=cap, rounded=rounded,
                  zero_field=field_free, lattice_dimension=len(basis), pair_lookahead=pair_lookahead,
                  target_interior_scale=interior,
                  attempts=[])
    for D in grids:
        stop = min(deadline, time.monotonic()+seconds/len(grids))
        record = dict(denominator=D, status="bounded_no_verified_incumbent", restarts=0, paired_repairs=0,
                      lowest_active_deficit=None, added_full_cube_cuts=0)
        report["attempts"].append(record)
        old_size = -1
        for k in range(40):
            if time.monotonic() >= stop or len(active) > 6500:
                break
            if old_size != len(active):
                rows = np.asarray(sorted(active), dtype=np.uint64)
                req = D * semantic_minimum(parent, rows).astype(np.int64)
                ident = np.eye(len(scale), dtype=np.int64)
                A = np.vstack((features(rows, n)[1]*scale, ident, -ident))
                b = np.r_[req, D*lo, -D*hi]
                delta = A@moves.T
                qr = weighted_qr(basis, A, D*target, b)
                old_size = len(active)
            perturb = 0 if k == 0 else rng.normal(0, .4 + (k % 4)*.25, len(target))
            seed = nearest(qr, D*target+perturb, basis)
            v, deficit, pair_moves = repair(seed, A, b, moves, delta, rng, stop, pair_lookahead=pair_lookahead)
            record["restarts"] += 1
            record["paired_repairs"] += pair_moves
            best = record["lowest_active_deficit"]
            record["lowest_active_deficit"] = deficit if best is None else min(best, deficit)
            if deficit:
                continue
            if np.any(eq@v) or np.any(A@v < b):
                raise AssertionError("integer repair escaped its certified lattice or cuts")
            q = v*scale
            bad, audit = oracle.scan(q.astype(float)/D, batch=256, deadline=stop)
            if bad is None:
                break
            if bad:
                fresh = set(bad)-active
                record["added_full_cube_cuts"] += len(fresh)
                active.update(fresh)
                continue
            fit = dict(parent, coefficients=q.tolist())
            child = grid_split(fit, axes, D)
            peak = max(map(abs, child["coefficients"]))
            if peak > D*cap or child["auxiliary_bits"]:
                raise AssertionError("numerator split exceeded the cap or lost radix coordinates")
            proof = verify_split(child)
            full_oracle = GrayHalfCubeOracle(dict(child, width=child["variables"]))
            bad, full = full_oracle.scan(child["coefficients"], exact=True, deadline=time.monotonic()+25)
            if (bad or full["status"] != "verified" or full["minimum_invalid_energy"] < D or
                    proof["all_zero_words"] != full["all_zero_words"] or
                    proof["unit_pairs"] != parent["modulus"]-1):
                raise ValueError("independent full-cube verification failed")
            child["verification"] = proof
            child["metrics"] = metrics(child)
            record.update(status="verified", normalized_maxQ=str(Fraction(peak, D)),
                          normalized_gap=str(Fraction(int(full["minimum_invalid_energy"]), D)),
                          primitive_grid_denominator=D//math.gcd(D, *child["coefficients"]),
                          independent_audit=full, candidate=child)
            break
        print(D, record["status"], record["lowest_active_deficit"], record.get("normalized_maxQ"), flush=True)
        atomic_json(output, report)
    report["status"] = "complete"
    atomic_json(output, report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--grids", nargs="+", type=int, default=(1, 2, 4, 8, 16, 32))
    p.add_argument("--seconds", type=int, choices=range(1, 91), default=48)
    p.add_argument("--route", nargs="+", type=int)
    p.add_argument("--cap", type=int, choices=range(16, 97))
    p.add_argument("--rounded", action="store_true")
    p.add_argument("--pair-lookahead", action="store_true")
    p.add_argument("--push-interior", action="store_true",
                   help="spend available cap headroom on rounding margin")
    a = p.parse_args()
    if a.output.exists() or len(a.grids) > 8 or any(g not in (1, 2, 4, 8, 16, 32, 64) for g in a.grids):
        p.error("fresh output and bounded dyadic grids required")
    search(a.source, a.output, a.grids, a.seconds, a.route, a.cap, a.rounded,
           a.pair_lookahead, a.push_interior)


if __name__ == "__main__":
    main()
