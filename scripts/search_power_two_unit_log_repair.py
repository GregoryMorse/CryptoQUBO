#!/usr/bin/env python3
"""Jointly repair only the failing rows of a near unit-log codebook.

An alternating-LP diagnostic supplies one auxiliary word for every valid
input and floating QUBO coefficients.  Rows already at zero energy are fixed
to their selected words.  Only the remaining input groups retain selector
variables in the exact Gurobi model.  For the best r=9 diagnostic this cuts
the codebook decision from 128*32 to 28*32 candidate witnesses while retaining
global lazy separation over every lifted assignment.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_power_two_unit_log_qubo import (
  _features,
  _graph,
  search,
)


def _diagnostic(
    path: Path,
    tolerance: float,
    maximum_fixed: int | None,
) -> tuple[
    int,
    int,
    dict[int, tuple[int, ...]],
    dict[int, tuple[int, ...]],
    dict[str, object],
]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  attempt = payload["attempts"][0]
  best = attempt.get("best")
  if not best or not {
      "selected_rows", "floating_coefficients"
  } <= set(best):
    raise ValueError("diagnostic has no floating codebook")
  exponent = int(attempt["exponent"])
  auxiliary_bits = int(attempt["auxiliary_variables"])
  width = exponent - 2
  original_bits = 2 * width
  graph = _graph(exponent)
  selected_rows = [int(row) for row in best["selected_rows"]]
  coefficients = [float(value) for value in best["floating_coefficients"]]
  if len(selected_rows) != len(graph):
    raise ValueError("diagnostic does not cover every graph input")
  labels = {}
  energies = {}
  for z_value, (original, row) in enumerate(zip(graph, selected_rows)):
    expected_original = sum(
      int(bit) << bit_index
      for bit_index, bit in enumerate(original)
    )
    if row & ((1 << original_bits) - 1) != expected_original:
      raise ValueError("diagnostic row has the wrong original assignment")
    word = row >> original_bits
    label = tuple(
      (word >> bit) & 1 for bit in range(auxiliary_bits)
    )
    labels[z_value] = label
    bits = tuple(
      (row >> bit) & 1
      for bit in range(original_bits + auxiliary_bits)
    )
    energies[z_value] = sum(
      coefficient * feature
      for coefficient, feature in zip(coefficients, _features(bits))
    )
  eligible = [
    value for value, energy in energies.items()
    if abs(energy) <= tolerance
  ]
  eligible.sort(key=lambda value: (abs(energies[value]), value))
  if maximum_fixed is not None:
    eligible = eligible[:maximum_fixed]
  fixed = {value: labels[value] for value in eligible}
  summary = {
    "diagnostic": str(path),
    "diagnostic_score": best.get("score"),
    "tolerance": tolerance,
    "fixed_inputs": len(fixed),
    "repair_inputs": len(graph) - len(fixed),
    "fixed_z_values": sorted(fixed),
    "repair_z_values": sorted(set(range(len(graph))) - set(fixed)),
    "maximum_fixed_energy": max(
      (abs(energies[value]) for value in fixed), default=0.0
    ),
    "minimum_repair_energy": min(
      (
        abs(energy) for value, energy in energies.items()
        if value not in fixed
      ),
      default=0.0,
    ),
  }
  return exponent, auxiliary_bits, fixed, labels, summary


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("diagnostic", type=Path)
  parser.add_argument("--tolerance", type=float, default=1e-7)
  parser.add_argument("--maximum-fixed", type=int)
  parser.add_argument("--coefficient-bound", type=float, default=64)
  parser.add_argument("--timeout", type=float, default=21600)
  parser.add_argument("--threads", type=int, default=16)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=64)
  parser.add_argument("--lazy-separation-batch", type=int, default=1024)
  parser.add_argument("--outer-separation-batch", type=int, default=0)
  parser.add_argument("--output", type=Path)
  parser.add_argument("--floating-checkpoint", type=Path)
  args = parser.parse_args()
  if args.tolerance < 0:
    parser.error("tolerance must be nonnegative")
  try:
    exponent, auxiliaries, fixed, initial, summary = _diagnostic(
      args.diagnostic, args.tolerance, args.maximum_fixed
    )
  except (OSError, ValueError, KeyError) as error:
    parser.error(str(error))
  print(json.dumps({"repair": summary}), flush=True)
  result = search(
    exponent,
    auxiliaries,
    coefficient_bound=args.coefficient_bound,
    timeout=args.timeout,
    fixed_full_labels=fixed,
    initial_full_labels=initial,
    backend="gurobi",
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    lazy_separation_batch=args.lazy_separation_batch,
    outer_separation_batch=args.outer_separation_batch,
    solution_checkpoint=args.floating_checkpoint,
  )
  result["repair"] = summary
  print(json.dumps(result), flush=True)
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
      json.dumps({"attempts": [result]}, indent=2) + "\n",
      encoding="utf-8",
    )


if __name__ == "__main__":
  main()
