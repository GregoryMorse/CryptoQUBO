"""Minimize exact fixed-codebook modular QUBO coefficients with Gurobi.

Representative discovery and coefficient polishing are deliberately separate:
once a zero-auxiliary codebook is known, this script first searches for the
smallest feasible maximum coefficient and then minimizes L1 norm at that
bound.  Every candidate is exhaustively verified before a certificate can be
updated.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import (
    synthesize_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import ComplementInvariantCegar


DEFAULT_CERTIFICATES = (
    ROOT
    / "research_results"
    / "fixed_modular_qubo"
    / "n43-k1-width7-complement-normalized.json",
    ROOT
    / "research_results"
    / "fixed_modular_qubo"
    / "n47-k1-width7-complement-alternating.json",
    ROOT
    / "research_results"
    / "fixed_modular_qubo"
    / "n53-k1-width8-complement-alternating-e.json",
)


def coefficient_metrics(coefficients) -> dict[str, int]:
    return {
        "maximum_absolute": max(map(abs, coefficients), default=0),
        "l1": sum(map(abs, coefficients)),
        "nonzero": sum(value != 0 for value in coefficients),
    }


def solve(
    solver: ComplementInvariantCegar,
    codebook,
    bound: int,
    *,
    minimize_l1: bool,
    timeout: float,
    threads: int,
    memory_gb: float,
):
    started = time.monotonic()
    encoding = synthesize_existential_modular_multiplication_qubo(
        solver.problem,
        0,
        coefficient_bound=bound,
        timeout=timeout,
        minimize_l1=minimize_l1,
        fixed_codebook=codebook,
        threads=threads,
        nodefile_start_gb=min(1.0, memory_gb / 4),
        soft_memory_limit_gb=memory_gb,
    )
    diagnostic = {
        "bound": bound,
        "objective": "l1" if minimize_l1 else "feasibility",
        "status": encoding.status,
        "seconds": round(time.monotonic() - started, 3),
    }
    if encoding.coefficients:
        diagnostic.update(coefficient_metrics(encoding.coefficients))
    print(json.dumps(diagnostic, sort_keys=True), flush=True)
    return encoding, diagnostic


def polish_certificate(
    path: Path,
    *,
    timeout: float,
    threads: int,
    memory_gb: float,
    write: bool,
    fixed_bound: int | None = None,
    skip_l1: bool = False,
) -> dict[str, object]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("status") != "sat" or not payload.get("coefficients"):
        raise ValueError(f"{path} is not a successful coefficient certificate")
    solver = ComplementInvariantCegar(
        payload["modulus"],
        payload["left_basis"],
        payload["right_basis"],
        target=payload["target"],
    )
    codebook = solver.complete_codebook(payload["selected_options"])
    original = tuple(int(value) for value in payload["coefficients"])
    original_metrics = coefficient_metrics(original)
    best = original
    best_bound = original_metrics["maximum_absolute"]
    searches = []

    def persist_incumbent(stage: str) -> None:
        """Atomically protect each verified improvement during a long run."""
        if not write or best == original:
            return
        checkpoint = dict(payload)
        checkpoint["coefficients"] = list(best)
        checkpoint["coefficient_polish_in_progress"] = {
            "stage": stage,
            "original": original_metrics,
            "incumbent": coefficient_metrics(best),
            "completed_searches": list(searches),
            "resource_limits": {
                "threads": threads,
                "soft_memory_gb": memory_gb,
                "seconds_per_solve": timeout,
            },
        }
        temporary = path.with_suffix(path.suffix + ".tmp")
        temporary.write_text(
            json.dumps(checkpoint, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        temporary.replace(path)

    if fixed_bound is not None:
        encoding, diagnostic = solve(
            solver,
            codebook,
            fixed_bound,
            minimize_l1=False,
            timeout=timeout,
            threads=threads,
            memory_gb=memory_gb,
        )
        searches.append(diagnostic)
        if encoding.coefficients:
            best = encoding.coefficients
            best_bound = max(map(abs, best))
            persist_incumbent("fixed_bound")
    else:
        lower = 1
        upper = best_bound - 1
        while lower <= upper:
            bound = (lower + upper) // 2
            encoding, diagnostic = solve(
                solver,
                codebook,
                bound,
                minimize_l1=False,
                timeout=timeout,
                threads=threads,
                memory_gb=memory_gb,
            )
            searches.append(diagnostic)
            if encoding.coefficients:
                best = encoding.coefficients
                best_bound = max(map(abs, best))
                persist_incumbent("bound_search")
                upper = best_bound - 1
            elif encoding.status == "unsat":
                lower = bound + 1
            else:
                # A resource-limited unknown is not an infeasibility proof.
                # It cannot improve the incumbent, but remains in metadata.
                lower = bound + 1

    if not skip_l1:
        polished, diagnostic = solve(
            solver,
            codebook,
            best_bound,
            minimize_l1=True,
            timeout=timeout,
            threads=threads,
            memory_gb=memory_gb,
        )
        searches.append(diagnostic)
        if polished.coefficients:
            best = polished.coefficients
            persist_incumbent("l1")
    best_metrics = coefficient_metrics(best)
    improved = (
        best_metrics["maximum_absolute"],
        best_metrics["l1"],
    ) < (
        original_metrics["maximum_absolute"],
        original_metrics["l1"],
    )
    result = {
        "certificate": path.name,
        "original": original_metrics,
        "result": best_metrics,
        "improved": improved,
        "searches": searches,
        "resource_limits": {
            "threads": threads,
            "soft_memory_gb": memory_gb,
            "seconds_per_solve": timeout,
        },
    }
    if write and improved:
        payload["coefficients"] = list(best)
        payload["coefficient_polish"] = result
        payload.pop("coefficient_polish_in_progress", None)
        temporary = path.with_suffix(path.suffix + ".tmp")
        temporary.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        temporary.replace(path)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "certificates",
        nargs="*",
        type=Path,
        default=DEFAULT_CERTIFICATES,
    )
    parser.add_argument("--timeout", type=float, default=180.0)
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--memory-gb", type=float, default=4.0)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--fixed-bound", type=int)
    parser.add_argument("--skip-l1", action="store_true")
    args = parser.parse_args()
    if args.timeout <= 0:
        raise ValueError("timeout must be positive")
    if args.threads < 1:
        raise ValueError("threads must be positive")
    if args.memory_gb <= 0:
        raise ValueError("memory limit must be positive")
    if args.fixed_bound is not None and args.fixed_bound < 1:
        raise ValueError("fixed bound must be positive")
    for path in args.certificates:
        polish_certificate(
            path,
            timeout=args.timeout,
            threads=args.threads,
            memory_gb=args.memory_gb,
            write=args.write,
            fixed_bound=args.fixed_bound,
            skip_l1=args.skip_l1,
        )


if __name__ == "__main__":
    main()
