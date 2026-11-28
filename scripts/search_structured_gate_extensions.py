#!/usr/bin/env python3
"""Extend the exact bounded technology catalog for core gate families."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.bounded_symmetric_gate_qubo import (
  synthesize_bounded_symmetric_gate_portfolio,
)
from compiler.symmetric_gate_technology import best_symmetric_gate_cell


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_structured_gate_bounded.json"


def family_specs(width: int):
  return (
    ("and", (width,)),
    ("xor", tuple(range(1, width + 1, 2))),
    ("majority", tuple(range((width + 1) // 2, width + 1))),
  )


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def render(payload: dict) -> str:
  lines = [
    "# Exact bounded structured-gate extensions (generated)",
    "# proven=minimum auxiliary count in the functional-popcount-state model",
  ]
  for entry in payload["entries"]:
    best = entry["best"]
    lines.append(
      f"n={entry['input_count']} family={entry['family']} cap={entry['cap']} "
      f"aux={best['auxiliary_count']} "
      f"Q={best.get('maximum_absolute_coefficient', best.get('max_abs_coefficient'))} "
      f"proven={int(entry['minimum_auxiliary_proven_within_symmetric_model'])} "
      f"source={best['source']}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--widths", type=int, nargs="+", default=(7, 8))
  parser.add_argument("--caps", type=int, nargs="+", default=(2, 4, 8))
  parser.add_argument(
    "--families", nargs="+", choices=("and", "xor", "majority"),
    default=("and", "xor", "majority"),
  )
  parser.add_argument("--maximum-auxiliary-search", type=int)
  parser.add_argument("--timeout-per-gauge", type=float, default=2.0)
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  entries = []
  if args.output.exists():
    entries = json.loads(args.output.read_text(encoding="utf-8"))["entries"]
  completed = {
    (entry["input_count"], entry["family"], entry["cap"])
    for entry in entries
  }
  for width in sorted(set(args.widths)):
    for family, accepted in family_specs(width):
      if family not in args.families:
        continue
      for cap in sorted(set(args.caps)):
        if (width, family, cap) in completed:
          continue
        incumbent = best_symmetric_gate_cell(width, accepted, cap)
        if incumbent is None:
          continue
        best = {
          "source": incumbent.source,
          "input_count": width,
          "accepted_weights": list(accepted),
          "accept_mask": sum(1 << value for value in accepted),
          "auxiliary_count": incumbent.auxiliary_count,
          "coefficient_cap": cap,
          "input_complements": list(incumbent.input_complements),
          "output_complement": incumbent.output_complement,
          "coefficients": list(incumbent.coefficients),
          "witness_by_weight": list(incumbent.selector_values),
          "maximum_absolute_coefficient": (
            incumbent.maximum_absolute_coefficient
          ),
          "nonzero_coefficients": incumbent.nonzero_coefficients,
          "l1_norm": incumbent.l1_norm,
          "verified": incumbent.verify(),
        }
        attempts = []
        stop = incumbent.auxiliary_count
        if args.maximum_auxiliary_search is not None:
          stop = min(stop, args.maximum_auxiliary_search + 1)
        for auxiliary in range(stop):
          result = synthesize_bounded_symmetric_gate_portfolio(
            width, accepted, auxiliary, cap,
            timeout_per_gauge=args.timeout_per_gauge,
            threads=args.threads, polish=False,
          )
          attempts.append({
            "auxiliary_count": auxiliary,
            "status": result.status,
            "seconds": result.seconds,
          })
          print(
            f"n={width} {family} cap={cap} aux={auxiliary} "
            f"{result.status}", flush=True,
          )
          if result.status == "sat":
            best = {"source": "exact symmetric synthesis", **result.record()}
            break
        minimum_proven = all(
          attempt["status"] == "unsat"
          for attempt in attempts
          if attempt["auxiliary_count"] < best["auxiliary_count"]
        ) and {
          attempt["auxiliary_count"] for attempt in attempts
          if attempt["status"] == "unsat"
        } == set(range(best["auxiliary_count"]))
        entries.append({
          "input_count": width,
          "family": family,
          "accept_mask": sum(1 << value for value in accepted),
          "accepted_weights": list(accepted),
          "cap": cap,
          "best": best,
          "minimum_auxiliary_proven_within_symmetric_model": minimum_proven,
          "attempts": attempts,
        })
        payload = {
          "format": "cryptoqubo.bounded-structured-gate-catalog.v1",
          "proof_scope": (
            "minimum claims are exact in the permutation-symmetric "
            "functional-popcount-witness model; SAT cells are global QUBOs"
          ),
          "entries": entries,
        }
        atomic_json(args.output, payload)
        args.output.with_suffix(".txt").write_text(
          render(payload), encoding="utf-8"
        )
  print(f"wrote {len(entries)} structured extensions to {args.output}")


if __name__ == "__main__":
  main()
