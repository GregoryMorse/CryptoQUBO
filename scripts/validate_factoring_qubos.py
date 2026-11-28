"""Exhaustive small-domain validation for fixed-product QUBO builders."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from sat_qubo.factoring_qubo import (  # noqa: E402
    check_bqm,
    get_multiplication_factoring_qubo,
    load_num,
)


def validate_method(method: str, maximum_target: int, basecase: int) -> dict:
    started = time.perf_counter()
    assignments = 0
    zero_witnesses = 0
    for target in range(1, maximum_target + 1):
        width = target.bit_length()
        pbits = max(1, (width + 1) // 2)
        qbits = max(1, width // 2)
        pvars, qvars, bqm, const, submap, _ = (
            get_multiplication_factoring_qubo(
                target,
                pbits,
                qbits,
                method=method,
                basecase=basecase,
            )
        )
        for left in range(1 << pbits):
            for right in range(1 << qbits):
                valid = left * right == target
                check_bqm(
                    {
                        **load_num(pvars, left),
                        **load_num(qvars, right),
                    },
                    bqm,
                    const,
                    submap,
                    iseq=valid,
                )
                assignments += 1
                zero_witnesses += valid
    return {
        "method": method,
        "maximum_target": maximum_target,
        "targets": maximum_target,
        "assignments": assignments,
        "zero_witnesses": zero_witnesses,
        "seconds": time.perf_counter() - started,
        "status": "proved_exhaustively",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--maximum-target", type=int, default=512)
    parser.add_argument(
        "--methods",
        nargs="+",
        choices=("gradeschool", "karatsuba"),
        default=("gradeschool", "karatsuba"),
    )
    parser.add_argument("--basecase", type=int, default=3)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("research_results/factoring_qubo_small_validation.json"),
    )
    args = parser.parse_args()
    results = []
    for method in args.methods:
        print(f"validating {method} through {args.maximum_target}", flush=True)
        result = validate_method(method, args.maximum_target, args.basecase)
        print(result, flush=True)
        results.append(result)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
