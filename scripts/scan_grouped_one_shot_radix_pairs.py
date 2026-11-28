#!/usr/bin/env python3
"""LP-prefiltered grouped one-shot scan over a finite radix basis pool."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import get_qubo_unenc_solve
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.construct_leaf_gap_tree import one_shot_grouped_certificate


def atomic_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    temporary.replace(path)


def model_inputs(modulus: int, left_basis, right_basis):
    problem = ExistentialModularMultiplicationProblem(
        modulus, 1, tuple(left_basis), tuple(right_basis),
    )
    groups = problem.semantic_groups()
    group_ids = {
        semantic: index for index, semantic in enumerate(sorted(groups))
    }
    mintermgroups = {
        tuple(row): group_ids[semantic]
        for semantic, rows in groups.items()
        for row in rows
    }

    def relation(*row):
        split = len(problem.left_basis)
        left = sum(
            bit * weight
            for bit, weight in zip(row[:split], problem.left_basis)
        ) % modulus
        right = sum(
            bit * weight
            for bit, weight in zip(row[split:], problem.right_basis)
        ) % modulus
        return None if left * right % modulus == 1 else False

    return problem, mintermgroups, relation


def relaxation_status(
    modulus: int, left_basis, right_basis, *, coefficient_bound: int,
    timeout: float, threads: int,
) -> tuple[str, float]:
    problem, mintermgroups, relation = model_inputs(
        modulus, left_basis, right_basis,
    )
    started = time.monotonic()
    status = get_qubo_unenc_solve(
        relation, problem.n, 0, nomin=True, mtermgroups=mintermgroups,
        coefficient_bound=coefficient_bound, timeout=timeout,
        threads=threads, relax_integrality=True, status_only=True, msg=False,
    )
    return str(status), time.monotonic() - started


def ordered_pairs(bases, diagonal_only: bool):
    for index, basis in enumerate(bases):
        yield index, index, basis, basis
    if diagonal_only:
        return
    for left_index, left in enumerate(bases):
        for right_index in range(left_index + 1, len(bases)):
            yield left_index, right_index, left, bases[right_index]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int)
    parser.add_argument("--basis-file", type=Path, required=True)
    parser.add_argument("--coefficient-bound", type=int, default=2)
    parser.add_argument("--relaxation-timeout", type=float, default=1.0)
    parser.add_argument("--integer-timeout", type=float, default=3.0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--diagonal-only", action="store_true")
    parser.add_argument("--stop-on-sat", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    bases = tuple(
        tuple(map(int, basis))
        for basis in json.loads(args.basis_file.read_text(encoding="utf-8"))
    )
    records = []
    counts = Counter()
    started = time.monotonic()
    for left_index, right_index, left, right in ordered_pairs(
        bases, args.diagonal_only,
    ):
        lp_status, lp_seconds = relaxation_status(
            args.modulus, left, right,
            coefficient_bound=args.coefficient_bound,
            timeout=args.relaxation_timeout, threads=args.threads,
        )
        record = {
            "modulus": args.modulus,
            "target": 1,
            "left_index": left_index,
            "right_index": right_index,
            "left_basis": list(left),
            "right_basis": list(right),
            "auxiliary_bits": 0,
            "coefficient_bound": args.coefficient_bound,
            "relaxation_status": lp_status,
            "relaxation_seconds": lp_seconds,
        }
        if lp_status == "infeasible":
            record["status"] = "relaxation_unsat"
        else:
            certificate, report = one_shot_grouped_certificate(
                args.modulus, left, right,
                coefficient_bound=args.coefficient_bound,
                timeout=args.integer_timeout, threads=args.threads,
            )
            record["integer_report"] = report
            if certificate is None:
                record["status"] = (
                    "bounded_unsat"
                    if report["status"] == "infeasible" else "timeout"
                )
            else:
                record.update(certificate)
                record["status"] = "sat"
        records.append(record)
        counts[record["status"]] += 1
        atomic_json(args.output, {
            "format": "cryptoqubo.grouped-one-shot-radix-scan.v1",
            "status": "running",
            "modulus": args.modulus,
            "basis_file": str(args.basis_file),
            "basis_count": len(bases),
            "processed": len(records),
            "status_counts": dict(sorted(counts.items())),
            "elapsed_seconds": time.monotonic() - started,
            "records": records,
        })
        if record["status"] == "sat" and args.stop_on_sat:
            break
    payload = json.loads(args.output.read_text(encoding="utf-8"))
    payload["status"] = "complete"
    atomic_json(args.output, payload)
    print(json.dumps({
        key: payload[key] for key in (
            "modulus", "basis_count", "processed", "status_counts",
            "elapsed_seconds",
        )
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
