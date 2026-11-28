"""Find bounded-cap decoder expansions by exact integer coefficient splitting."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.positive_radix_split import overflow_covers, parallel_split, split_coordinate
from sat_qubo.modular_cache import _zero_auxiliary_terms, load_modular_cache
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    compile_shared_inverse_variant, inverse_leaf_fingerprint,
    metrics, shared_leaf_rank, verify_shared_leaf,
)
from scripts.polish_streaming_fixed_leaf import atomic_json


def portfolio(modulus, *, include_variants=False):
    yield "shared", compile_shared_inverse_leaf(modulus)
    left, right, q, aux = (load_modular_cache()[modulus, 1, False][i] for i in (2, 3, 6, 7))
    if not aux:
        leaf = dict(modulus=modulus, target=1, variables=len(left) + len(right),
                    auxiliary_bits=0, left_offset=0, right_offset=0,
                    left_weights=(*left, *([0] * len(right))),
                    right_weights=(*([0] * len(left)), *right), coefficients=q)
        leaf["verification"] = verify_shared_leaf(leaf)
        yield "legacy_disjoint", leaf
    if include_variants:
        db = json.loads(SHARED_CATALOG.read_bytes())
        for leaf in db.get("coefficient_frontier_variants", ()):
            if leaf["modulus"] == modulus and not leaf["auxiliary_bits"] and leaf["variables"] < 24:
                yield inverse_leaf_fingerprint(leaf), compile_shared_inverse_variant(leaf)


def scan(source, cap, extra, method):
    zeros = source["verification"]["all_zero_words"]
    n = source["variables"]
    # Zero-word gauges remove the raw constant. Nearby gauges allow a lower
    # routing burden from cancellations between incident signed couplers.
    gauges = {0, *zeros, *(w ^ (1 << i) for w in zeros for i in range(n))}
    stats = dict(gauges=len(gauges), within_constant_cap=0, covers=0, feasible=0,
                 minimum_cover=None)
    if method == "parallel":
        _, _, edges = _zero_auxiliary_terms(source["coefficients"], n)
        if any(abs(q) > 2 * cap for q in edges.values()):
            # Boolean gauges only flip the sign of a coupling. Parallel
            # splitting leaves a pair unchanged or divides it into two.
            stats["fixed_pair_peak_exceeds_twice_cap"] = True
            return stats, None
    winner = None
    for gauge in sorted(gauges):
        leaf = complement_shared_leaf(source, gauge)
        c, linear, couplers = _zero_auxiliary_terms(leaf["coefficients"], n)
        if abs(c) > cap:
            continue
        stats["within_constant_cap"] += 1
        for subset in overflow_covers(linear, couplers, cap, extra):
            stats["covers"] += 1
            width = len(subset)
            old = stats["minimum_cover"]
            stats["minimum_cover"] = width if old is None else min(width, old)
            if winner is not None and width > len(winner[2]):
                continue
            pressure = lambda i: sum(i in edge and abs(v) > cap for edge, v in couplers.items())
            ordered = sorted(subset, key=lambda i: (-pressure(i), -abs(linear[i]), i))
            # Different split orders can change the rounded residuals.
            for order in {tuple(ordered), tuple(reversed(ordered)), tuple(sorted(subset))}:
                for rounding_sign in (1, -1):
                    if not order:
                        continue
                    if method == "parallel":
                        child, stages = parallel_split(leaf, order, rounding_sign=rounding_sign)
                    else:
                        child, stages = leaf, []
                        for i in order:
                            child, stage = split_coordinate(child, i, rounding_sign=rounding_sign)
                            stages.append(stage)
                    if not stages or max(map(abs, child["coefficients"])) > cap:
                        continue
                    stats["feasible"] += 1
                    if winner is None or shared_leaf_rank(child) < shared_leaf_rank(winner[0]):
                        winner = child, gauge, stages
    if winner is None:
        return stats, None
    leaf, gauge, stages = winner
    leaf.update(metrics=metrics(leaf), construction_type="integer_positive_radix_split",
                radix_split_method=method,
                source_variables=n, source_parent_fingerprint=inverse_leaf_fingerprint(source),
                selected_complement_gauge_word=gauge, forced_coordinate_copies=len(stages),
                positive_radix_split_stages=stages)
    return stats, leaf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moduli", nargs="+", type=int, required=True)
    parser.add_argument("--cap", type=int, default=64)
    parser.add_argument("--extra", type=int, default=7)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--include-variants", action="store_true")
    parser.add_argument("--max-width", type=int,
                        help="optional output-width limit, e.g. 24 for whole-cube publication")
    parser.add_argument("--method", choices=("parallel", "sequential"), default="parallel")
    args = parser.parse_args()
    if args.output.exists() or not (1 <= args.extra <= 9 and 1 <= args.cap) or (
            args.max_width is not None and args.max_width < 2):
        parser.error("use a fresh file and a bounded extra-coordinate budget")
    report = dict(status="running", cap=args.cap, extra=args.extra, method=args.method,
                  include_variants=args.include_variants, maximum_output_width=args.max_width, records=[])
    for m in args.moduli:
        candidates = []
        for name, source in portfolio(m, include_variants=args.include_variants):
            extra = args.extra if args.max_width is None else min(args.extra, args.max_width-source["variables"])
            stats, leaf = scan(source, args.cap, extra, args.method)
            row = dict(modulus=m, source=name, source_metrics=metrics(source), scan=stats,
                       candidate=leaf)
            report["records"].append(row)
            if leaf:
                candidates.append(leaf)
            print(m, name, stats, None if leaf is None else (leaf["variables"], leaf["metrics"]),
                  flush=True)
            atomic_json(args.output, report)
        if args.verify and candidates:
            best = min(candidates, key=shared_leaf_rank)
            if best["variables"] <= 24:
                best["verification"] = verify_shared_leaf(best)
                atomic_json(args.output, report)
    report["status"] = "finished_bounded_split_search"
    atomic_json(args.output, report)


if __name__ == "__main__":
    main()
