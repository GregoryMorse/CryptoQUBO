#!/usr/bin/env python3
"""Generate exact direct-cell and bounded-state frontiers for core gates."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.symmetric_gate_technology import best_symmetric_gate_cell
from compiler.zero_aux_gate_qubo import synthesize_symmetric_gate_zero_aux


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_structured_gate_frontier.json"


def families(width: int) -> tuple[tuple[str, tuple[int, ...]], ...]:
  threshold = (width + 1) // 2
  return (
    ("and", (width,)),
    ("or", tuple(range(1, width + 1))),
    ("xor", tuple(weight for weight in range(width + 1) if weight & 1)),
    ("xnor", tuple(weight for weight in range(width + 1) if not weight & 1)),
    ("majority", tuple(range(threshold, width + 1))),
    ("minority", tuple(range(0, threshold))),
    ("exact_middle", (width // 2,)),
    ("nontrivial_range", tuple(range(1, width))),
    ("popcount_mod3_0", tuple(range(0, width + 1, 3))),
    ("popcount_mod3_1", tuple(range(1, width + 1, 3))),
  )


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def render(payload: dict) -> str:
  lines = [
    "# Structured Boolean gate QUBO frontier (generated)",
    "# direct: globally exact zero-private-aux optimum; cap entries use the best verified technology cell",
  ]
  for entry in payload["entries"]:
    direct = entry["direct_zero_aux"]
    direct_text = (
      f"Q={direct['maximum_absolute_coefficient']},nnz={direct['nonzero_coefficients']}"
      if direct["status"] == "sat" else direct["status"]
    )
    caps = "; ".join(
      f"Q<={cell['cap']}:aux={cell['auxiliary_count']},Q={cell['maximum_absolute_coefficient']},"
      f"proven={int(cell['minimum_auxiliary_proven_within_symmetric_model'])}"
      for cell in entry["bounded_cells"]
    )
    lines.append(
      f"n={entry['input_count']} family={entry['family']} K={tuple(entry['accepted_weights'])} "
      f"| direct={direct_text}; {caps}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum-width", type=int, default=2)
  parser.add_argument("--maximum-width", type=int, default=10)
  parser.add_argument("--caps", type=int, nargs="+", default=(2, 4, 8, 16))
  parser.add_argument("--timeout-per-gauge", type=float, default=10.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--no-polish", action="store_true")
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  entries = []
  for width in range(args.minimum_width, args.maximum_width + 1):
    seen = set()
    for family, accepted in families(width):
      if accepted in seen:
        continue
      seen.add(accepted)
      direct = synthesize_symmetric_gate_zero_aux(
        width, accepted, timeout_per_gauge=args.timeout_per_gauge,
        threads=args.threads, polish=not args.no_polish,
      )
      bounded = []
      for cap in sorted(set(args.caps)):
        cell = best_symmetric_gate_cell(width, accepted, cap)
        if cell is None:
          continue
        bounded.append({
          "cap": cap,
          "auxiliary_count": cell.auxiliary_count,
          "maximum_absolute_coefficient": cell.maximum_absolute_coefficient,
          "nonzero_coefficients": cell.nonzero_coefficients,
          "l1_norm": cell.l1_norm,
          "source": cell.source,
          "minimum_auxiliary_proven_within_symmetric_model": (
            cell.minimum_auxiliary_proven_within_symmetric_model
          ),
        })
      entry = {
        "input_count": width,
        "family": family,
        "accepted_weights": list(accepted),
        "direct_zero_aux": direct.record(),
        "bounded_cells": bounded,
      }
      entries.append(entry)
      print(
        f"n={width} {family} direct={direct.status} "
        f"Q={direct.maximum_absolute_coefficient}", flush=True,
      )
  payload = {
    "format": "cryptoqubo.structured-gate-frontier.v1",
    "priority": "private auxiliaries, max|Q|, nnz, L1",
    "direct_proof_scope": (
      "global exact integer QUBO feasibility with the output as an interface "
      "wire and no private auxiliaries; all inequivalent free-NOT gauges"
    ),
    "bounded_proof_scope": (
      "catalog minima are exact only within the permutation-symmetric "
      "functional-popcount-witness model; every SAT cell is globally valid"
    ),
    "entries": entries,
  }
  atomic_json(args.output, payload)
  args.output.with_suffix(".txt").write_text(render(payload), encoding="utf-8")
  print(f"wrote {len(entries)} entries to {args.output}")


if __name__ == "__main__":
  main()
