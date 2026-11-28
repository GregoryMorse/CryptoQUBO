"""Refit a small inverse separator for a fixed budget of parallel copy ports."""

import argparse
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, OptimizeWarning, linprog, milp

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.positive_radix_split import balanced_parallel_split, parallel_split
from compiler.positive_radix_split_certificate import verify as verify_split
from compiler.routed_integer_guards import solve_routed_master
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.polish_upper_prime_zerofield import centered_rows


FIELDS = ("modulus", "target", "variables", "auxiliary_bits", "left_offset", "right_offset",
          "left_weights", "right_weights", "coefficients")


def routed_columns(n, axes, cap, *, rounded=False, balanced_guards=False):
    """An integer lattice and box sufficient for a rounding-free two-view split."""
    split = set(axes)
    scale = np.array([1 + (i in split) for i in range(n)] +
                     [1 + bool(split.intersection(edge)) for edge in combinations(range(n), 2)] + [1])
    lo = np.full(len(scale), -cap, dtype=int)
    hi = np.full(len(scale), cap, dtype=int)
    if balanced_guards:
        # Necessary native limits when the signs and penalties are variables.
        # The exact integer model separately enforces the guard inequalities.
        lo, hi = lo*scale, hi*scale
        for i in split:
            lo[i] -= 2*(cap//2)
            hi[i] -= 2
        scale[:] = 1
    elif rounded:
        # An affected coefficient can be odd.  The residual derivative has
        # at most n unit terms, so the disagreement penalty is at most n//2+1.
        lo, hi = lo*scale, hi*scale
        for i in split:
            hi[i] -= 2*(n//2+1)
        scale[:] = 1
    else:
        # With even coefficients each view needs just a unit equality penalty.
        for i in split:
            lo[i] -= 1
            hi[i] -= 1
    lo[-1] = hi[-1] = 0  # Gauge at a required zero.
    return scale, lo, hi


def routing_menu(parent, cap, copies, limit):
    n = parent["variables"]
    _, _, pairs = _zero_auxiliary_terms(parent["coefficients"], n)
    heavy = [(sum(1 << v for v in edge), abs(q) - cap) for edge, q in pairs.items() if abs(q) > cap]

    def rank(axes):
        mask = sum(1 << v for v in axes)
        unhit = [over for pair, over in heavy if not mask & pair]
        return (max(unhit, default=0), sum(unhit), len(unhit), axes)

    best = sorted(combinations(range(n), copies), key=rank)
    return [(axes, rank(axes)[:3]) for axes in best[:limit]]


def semantic_minimum(parent, native):
    B, _ = features(native, parent["variables"])
    left, right = [(parent[side+"_offset"]+B@np.asarray(parent[side+"_weights"])) % parent["modulus"]
                   for side in ("left", "right")]
    return (left*right % parent["modulus"] != 1).astype(np.int8)


def exact_route_gap_bound(lp, rows, F, rhs, zero, eq, lo, hi):
    """Turn a numeric LP dual into an independently replayable integer bound."""
    alpha = np.rint(-lp.ineqlin.marginals * 10**7).astype(np.int64)
    beta = np.rint(lp.eqlin.marginals * 10**7).astype(np.int64)
    if np.any(alpha < 0) or sum(map(abs, map(int, (*alpha, *beta)))) > 10**11:
        return None
    mass = int(alpha @ rhs)
    if mass <= 0:
        return None
    residual = alpha @ F + beta @ eq
    ceiling = int(residual @ np.where(residual >= 0, hi, lo))
    if ceiling >= mass:
        return None
    return dict(gap_upper_numerator=ceiling, gap_upper_denominator=mass,
                row_multipliers=[(int(w), int(a)) for w, a in zip(rows, alpha) if a],
                zero_multipliers=[(int(w), int(b)) for w, b in zip(zero, beta) if b],
                field_multipliers=[(i, int(b)) for i, b in enumerate(beta[len(zero):]) if b],
                residual=residual.tolist(), lower=lo.tolist(), upper=hi.tolist())


def lattice_basis(eq):
    from scripts.recover_dyadic_zero_lattice import full_smooth_kernel, reduce_basis
    try:
        basis, _ = full_smooth_kernel(eq)
    except ValueError:
        from scripts.recondition_leaf_integer_lattice import primitive_rational_kernel_basis
        basis = primitive_rational_kernel_basis(eq)
        basis = np.asarray(basis.tolist(), dtype=np.int64)
    if np.max(np.abs(basis), initial=0) > 10**5:
        raise ValueError("integer kernel exceeds the finite reducer envelope")
    try:
        basis, _ = reduce_basis(basis)
    except ImportError:
        from sympy import Matrix
        from scripts.recondition_leaf_integer_lattice import exact_lll_rows
        basis = np.asarray(exact_lll_rows(Matrix(basis.tolist())).tolist(), dtype=np.int64)
    if np.any(eq@basis.T) or np.max(np.abs(basis), initial=0) > 10**5:
        raise ValueError("exact zero lattice escaped its bounded coefficient envelope")
    return basis


def replay_rational_route(chart, axes, cap, oracle, relaxed, margin, scale, lo, hi, eq, F, rhs, deadline):
    """Certify a rational (not catalog-integer) point with a unit gap."""
    from scripts.probe_collective_rechart_teacher import exact_zero_parameterization
    tight = (rhs == 0) & (np.abs(F@relaxed) < 1e-7)
    ok = np.vstack((eq, F[tight]))
    try:
        _, _, proof = exact_zero_parameterization(ok)
    except ValueError:
        return None
    free, pivots, D = proof["free_columns"], proof["pivot_columns"], proof["denominator"]
    interior = (1 + 1/margin)/2
    for S in (256, 4096, 65536, 1048576):
        rounded = [int(round(relaxed[i]*interior*S)) for i in free]
        v = [0]*len(lo)
        for i, a in zip(free, rounded):
            v[i] = D*a
        for i, row in zip(pivots, proof["integer_reduced_rows"]):
            v[i] = -sum(int(row[j])*a for j, a in zip(free, rounded))
        divisor = math.gcd(D*S, *v)
        denom = D*S//divisor
        v = [x//divisor for x in v]
        if any(not int(a)*denom <= b <= int(c)*denom for a, b, c in zip(lo, v, hi)):
            continue
        numer = [int(s)*x for s, x in zip(scale, v)]
        # Stay in the exact integer range of both the oracle and its audited
        # minimum-energy report (which passes through binary64).
        if sum(map(abs, numer))*4 + 12*denom*len(axes) >= 2**52:
            continue
        if np.any(ok@np.asarray(v, dtype=np.int64)):
            raise AssertionError("rational rounding lost an exact zero equation")
        bad, audit = oracle.scan(numer, exact=True, deadline=deadline, batch=256)
        if bad or audit["status"] != "verified" or audit["minimum_invalid_energy"] < denom:
            continue
        n = chart["variables"]
        parent = {**{k:chart[k] for k in FIELDS}, "coefficients": [2*x for x in numer]}
        child, stages = parallel_split(parent, axes)
        denom *= 2
        c, h, edges = _zero_auxiliary_terms(child["coefficients"], child["variables"])
        for receipt in stages:
            j, k = receipt["axis"], receipt["duplicate"]
            if receipt["disagreement_penalty"] != 1:
                raise AssertionError("exact rational views cannot require rounding")
            h[j] += denom-1
            h[k] += denom-1
            edges[j, k] -= 2*(denom-1)
        child["coefficients"] = _zero_auxiliary_vector(c, h, edges)
        peak = max(map(abs, child["coefficients"]))
        if peak > cap*denom or child["auxiliary_bits"] != 0:
            raise AssertionError("rational plan escaped the route cap or auxiliary budget")
        child["positive_radix_split"] = dict(parent=parent, parent_fingerprint=inverse_leaf_fingerprint(parent),
                                             complement_word=0, axes=axes)
        check = verify_split(child, deadline=deadline)
        if check["unit_pairs"] != chart["modulus"]-1:
            raise AssertionError("rational route lost a unit inverse pair")
        return dict(coefficient_denominator=denom, child_numerator_model=child,
                    peak_coefficient_numerator=peak, parent_integer_audit=audit,
                    verification=check, normalized_invalid_gap_at_least=1,
                    variables=n+len(axes), catalog_integer_point=False)
    return None


def fit(chart, axes, cap, deadline, *, max_lp=12, integer_seconds=5, zero_field=True,
        rounded=False, lattice=False, rational_only=False, balanced_guards=False,
        backend="highs", hint=None):
    n = chart["variables"]
    zero = chart["verification"]["all_zero_words"]
    if 0 not in zero:
        raise ValueError("a fixed witness must be gauged to word zero")
    scale, lo, hi = routed_columns(n, axes, cap, rounded=rounded, balanced_guards=balanced_guards)
    _, zf = features(zero, n)
    equations = np.vstack((zf, centered_rows(n))) if zero_field else zf
    eq = equations * scale
    active = {w ^ (1 << i) for w in zero for i in range(n)} - set(zero)
    active.update(map(int, np.random.default_rng(67).choice(1 << n, size=256, replace=False)))
    oracle = GrayHalfCubeOracle(dict(chart, width=n))
    trials = []
    bounds = list(zip(lo, hi)) + [(0, 32)]
    best = None
    basis = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", OptimizeWarning)
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        for phase, steps in (("real", max_lp), ("integer", 3)):
            for _ in range(steps):
                remaining = deadline - time.monotonic()
                if remaining < .25:
                    return trials, None
                rows = np.array(sorted(active), dtype=np.uint64)
                rhs = semantic_minimum(chart, rows)
                F = features(rows, n)[1] * scale
                if phase == "real":
                    lp = linprog(np.r_[np.zeros(len(scale)), -1.], A_ub=np.c_[-F, rhs],
                                 b_ub=np.zeros(len(rows)), A_eq=np.c_[eq, np.zeros(len(eq))],
                                 b_eq=np.zeros(len(eq)), bounds=bounds, method="highs",
                                 options={"threads": 1, "time_limit": min(remaining, 4.)})
                    margin = float(lp.x[-1]) if lp.x is not None else None
                    step = dict(phase=phase, rows=len(rows), solver_status=int(lp.status), relaxed_gap=margin)
                    trials.append(step)
                    if margin is None or margin < 1-1e-7:
                        if lp.status == 0:
                            proof = exact_route_gap_bound(lp, rows, F, rhs, zero, eq, lo, hi)
                            if proof is not None:
                                step["exact_route_gap_bound"] = proof
                        return trials, None
                    q = lp.x[:-1] * scale
                    bad, audit = oracle.scan(q/margin, deadline=deadline, batch=256)
                else:
                    if lattice and basis is None and not balanced_guards:
                        from compiler.active_margin_lattice_rounding import candidates
                        try:
                            basis = lattice_basis(eq)
                        except (ValueError, ImportError, OverflowError) as error:
                            trials.append(dict(phase="lattice_setup", status="unavailable", error=str(error)))
                            lattice = False
                        if basis is not None:
                            raw = features(rows, n)[1]
                            step = dict(phase="lattice_rounding", dimension=len(basis), proposals=0,
                                        passing_active_box=0, smallest_box_deficit=None)
                            trials.append(step)
                            for v in candidates(basis*scale, np.zeros(len(scale), dtype=np.int64), q, raw, rhs,
                                                scales=(0., .18, .55, 1.5), steps=80):
                                if time.monotonic()>=deadline:
                                    break
                                step["proposals"] += 1
                                v = np.asarray(v, dtype=np.int64)
                                if np.any(raw@v-rhs < 0):
                                    continue
                                w = v//scale
                                deficit = int(max(0, (lo-w).max(), (w-hi).max()))
                                prev = step["smallest_box_deficit"]
                                step["smallest_box_deficit"] = deficit if prev is None else min(prev, deficit)
                                if deficit:
                                    continue
                                step["passing_active_box"] += 1
                                bad, audit = oracle.scan(v, exact=True, deadline=deadline, batch=256)
                                if not bad and audit["status"] == "verified":
                                    best = v.tolist()
                                    break
                            if best is not None:
                                break
                    if basis is None:
                        dim, box, C = len(scale), Bounds(lo, hi), (LinearConstraint(F, rhs, np.inf),
                                                                  LinearConstraint(eq, 0, 0))
                    else:
                        dim, box = len(basis), Bounds(-np.inf, np.inf)
                        C = (LinearConstraint(F@basis.T, rhs, np.inf), LinearConstraint(basis.T, lo, hi))
                    remaining = deadline-time.monotonic()
                    if remaining < .25:
                        return trials, None
                    if balanced_guards:
                        model = solve_routed_master(F, rhs, eq, lo, hi, n, axes, cap, min(remaining, integer_seconds),
                                                      backend=backend, hint=hint if hint is not None else q)
                    else:
                        model = milp(np.zeros(dim), integrality=np.ones(dim), bounds=box, constraints=C,
                                     options={"threads": 1, "time_limit": min(remaining, integer_seconds), "node_limit": 8000})
                    step = dict(phase=phase, rows=len(rows), solver_status=model.status)
                    trials.append(step)
                    if model.x is None:
                        return trials, None
                    v = np.rint(model.x).astype(np.int64)
                    if basis is not None:
                        v = v@basis
                    if np.any(v < lo) or np.any(v > hi) or np.any(eq@v):
                        raise ValueError("reported integer candidate violated an exact coefficient constraint")
                    q = v * scale
                    bad, audit = oracle.scan(q, exact=True, deadline=deadline, batch=256)
                step.update(scan_status=audit["status"], cut_count=len(bad) if bad is not None else None)
                if bad is None:
                    return trials, None
                if not bad:
                    if phase == "real" and rational_only:
                        proof = replay_rational_route(chart, axes, cap, oracle, lp.x[:-1], margin,
                                                      scale, lo, hi, eq, F, rhs, deadline)
                        if proof is not None:
                            step["rational_route_certificate"] = proof
                        return trials, None
                    if phase == "integer":
                        best = list(map(int, q))
                    break
                fresh = set(bad) - active
                if not fresh:
                    return trials, None
                active.update(fresh)
            else:
                return trials, None
        if best is None:
            return trials, None
    parent = {**{k: chart[k] for k in FIELDS}, "coefficients": best}
    parent["verification"] = verify_shared_leaf(parent)
    if not axes:
        parent.update(construction_type="native_inverse_separator_refit", source_variables=n,
                      global_minimality_proved=False, legacy_disjoint_radix_entry=False)
        parent["metrics"] = metrics(parent)
        return trials, parent
    if balanced_guards:
        result = balanced_parallel_split(parent, axes, cap)
        if result is None:
            raise AssertionError("independent guard planner rejected the joint integer fit")
        child, steps = result
    else:
        child, steps = parallel_split(parent, axes)
    child["positive_radix_split"] = dict(parent={k: parent[k] for k in FIELDS},
                                         parent_fingerprint=inverse_leaf_fingerprint(parent),
                                         complement_word=0, axes=axes)
    child.update(construction_type="coefficient_refit_for_routed_affine_radix_split",
                 source_variables=n, forced_coordinate_copies=len(axes), positive_radix_split_stages=steps,
                 global_minimality_proved=False, legacy_disjoint_radix_entry=False)
    child["verification"] = verify_split(child)
    child["metrics"] = metrics(child)
    if child["metrics"]["maxQ"] > cap or child["auxiliary_bits"]:
        raise AssertionError("routed coefficient construction missed its budget")
    return trials, child


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--modulus", type=int, choices=(41, 43, 47, 53, 59, 61, 67), default=67)
    p.add_argument("--cap", type=int, choices=range(8, 97), default=64)
    p.add_argument("--copies", type=int, choices=range(9), default=7)
    p.add_argument("--profiles", type=int, choices=range(1, 33), default=10)
    p.add_argument("--route", type=int, nargs="+", help="test one explicit zero-based split-port set")
    p.add_argument("--seconds", type=int, choices=range(1, 91), default=70)
    p.add_argument("--integer-seconds", type=int, choices=range(1, 46), default=5)
    p.add_argument("--allow-fields", action="store_true")
    p.add_argument("--lattice", action="store_true")
    p.add_argument("--rounded", action="store_true")
    p.add_argument("--balanced-guards", action="store_true",
                   help="jointly fit balanced rounding signs and their exact guards")
    p.add_argument("--backend", choices=("highs", "scip"), default="highs")
    p.add_argument("--seed-grid", type=Path, help="replay a verified grid point before using it as a SCIP hint")
    p.add_argument("--rational-only", action="store_true",
                   help="certify rational two-view feasibility without searching for integer coefficients")
    args = p.parse_args()
    if (args.output.exists() or args.rational_only and (args.rounded or args.balanced_guards or not args.copies)
            or args.backend != "highs" and not args.balanced_guards or args.balanced_guards and args.copies > 6
            or args.seed_grid is not None and (args.backend != "scip" or args.route is None)):
        p.error("fresh receipt required")
    source_stamp = digest(SHARED_CATALOG)
    source = compile_shared_inverse_leaf(args.modulus)
    zero = source["verification"]["all_zero_words"]
    gauges = []
    for g in zero:
        chart = complement_shared_leaf(source, g)
        chart["verification"] = {"all_zero_words": [w^g for w in zero]}
        gauges.append((g, chart))
    hint = None
    if args.seed_grid is not None:
        seed_receipt = json.loads(args.seed_grid.read_bytes())
        entry = min((r for r in seed_receipt["attempts"] if r["status"]=="verified"), key=lambda r:r["denominator"])
        seed = entry["candidate"]["positive_radix_split"]["parent"]
        if (seed["modulus"] != args.modulus or tuple(sorted(args.route)) != tuple(seed_receipt["axes"])):
            raise ValueError("grid hint changed modulus or route")
        same = lambda chart: all(chart[k]==seed[k] if k.endswith("_offset") else list(chart[k])==list(seed[k])
                                 for k in ("left_offset", "right_offset", "left_weights", "right_weights"))
        gauges = [(g,c) for g,c in gauges if same(c)]
        if not gauges:
            raise ValueError("grid hint does not share the current affine chart")
        bad, checked = GrayHalfCubeOracle(dict(seed, width=source["variables"])).scan(seed["coefficients"], exact=True)
        if (bad or checked["status"] != "verified" or checked["minimum_invalid_energy"] < entry["denominator"]
                or not set(gauges[0][1]["verification"]["all_zero_words"]) <= set(checked["all_zero_words"])):
            raise ValueError("seed grid failed its parent replay")
        hint = np.asarray(seed["coefficients"], dtype=float)/entry["denominator"]
    if args.route is not None:
        axes = tuple(sorted(set(args.route)))
        if len(axes) != args.copies or not all(0 <= i < source["variables"] for i in axes):
            p.error("one distinct in-range axis per requested copy required")
        menu = [(axes, None)]
    else:
        menu = routing_menu(source, args.cap, args.copies, args.profiles)
    report = dict(status="running", source_shared_sha256=source_stamp, modulus=args.modulus, cap=args.cap,
                  copies=args.copies, parent_fingerprint=inverse_leaf_fingerprint(source),
                  zero_field=not args.allow_fields, lattice=args.lattice, rounded=args.rounded,
                  balanced_guards=args.balanced_guards, backend=args.backend,
                  seed_grid_sha256=digest(args.seed_grid) if args.seed_grid else None,
                  profiles=[], candidate=None,
                  scope="Fixed original witnesses, one zero-word gauge per axis set and a sufficient route box. Numerical solver failures are not general no-go results.")
    stop = time.monotonic()+args.seconds
    for i, (axes, rank) in enumerate(menu):
        if time.monotonic() >= stop:
            break
        def gauge_rank(record):
            g, chart = record
            _, h, _ = _zero_auxiliary_terms(chart["coefficients"], chart["variables"])
            return (sum(max(0, abs(q)-args.cap*(1+(j in axes))) for j, q in enumerate(h)), g)
        gauge, chart = min(gauges, key=gauge_rank)
        trials, child = fit(chart, axes, args.cap, min(stop, time.monotonic()+max(6, args.seconds/len(menu))),
                            zero_field=not args.allow_fields, lattice=args.lattice, rounded=args.rounded,
                            rational_only=args.rational_only, integer_seconds=args.integer_seconds,
                            balanced_guards=args.balanced_guards, backend=args.backend, hint=hint)
        report["profiles"].append(dict(axes=axes, incumbent_unhit_rank=rank, gauge=gauge, trials=trials))
        brief = dict(trials[-1]) if trials else {}
        if proof := brief.pop("exact_route_gap_bound", None):
            brief["exact_gap_upper"] = proof["gap_upper_numerator"]/proof["gap_upper_denominator"]
        if proof := brief.pop("rational_route_certificate", None):
            brief["rational_width"] = proof["variables"]
            brief["rational_peak"] = proof["peak_coefficient_numerator"]/proof["coefficient_denominator"]
        print("ROUTE", i, axes, rank, brief, flush=True)
        if child is not None and (report["candidate"] is None or
                                  shared_leaf_rank(child) < shared_leaf_rank(report["candidate"])):
            report["candidate"] = child
        atomic_json(args.output, report)
        if child is not None:
            break
    if digest(SHARED_CATALOG) != source_stamp:
        raise ValueError("catalog changed while fitting the route")
    rational = any("rational_route_certificate" in trial for row in report["profiles"] for trial in row["trials"])
    report["status"] = ("verified" if report["candidate"] is not None else
                        "rational_only_verified" if rational else "bounded_no_verified_incumbent")
    atomic_json(args.output, report)


if __name__ == "__main__":
    main()
