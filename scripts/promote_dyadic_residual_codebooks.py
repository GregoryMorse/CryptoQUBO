#!/usr/bin/env python3
"""Verify and promote exact r=10 residual codebooks into a data catalog."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (  # noqa: E402
  FixedWitnessQubo, verify_fixed_witness_qubo,
)
from scripts.search_residual_latent_codebook import _instance  # noqa: E402


def _paths(roots):
  for root in roots:
    if root.is_dir():
      yield from sorted(root.rglob("*.json"))
    else:
      yield root


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("records", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  residual, predicate, _known = _instance(args.target)

  unique = {}
  for path in _paths(args.records):
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("status") != "sat" or not payload.get("verified"):
      continue
    auxiliary_count = int(payload["auxiliary_count"])
    masks = tuple(map(int, payload["auxiliary_truth_masks"]))
    coefficients = tuple(map(int, payload["coefficients"]))
    if len(masks) != auxiliary_count:
      raise AssertionError(f"bad auxiliary dimension in {path}")
    columns = tuple(
      tuple((mask >> row) & 1 for row in range(1 << 7))
      for mask in masks
    )
    encoding = FixedWitnessQubo(
      "sat", 7, auxiliary_count, coefficients, columns,
      0, 0, 0.0, "promoted residual codebook",
    )
    verified, message = verify_fixed_witness_qubo(predicate, encoding)
    if not verified:
      raise AssertionError(f"invalid codebook {path}: {message}")
    width = 7 + auxiliary_count
    pair_values = coefficients[1 + width:]
    degrees = [0] * width
    pair_position = 0
    for first in range(width):
      for second in range(first + 1, width):
        if pair_values[pair_position]:
          degrees[first] += 1
          degrees[second] += 1
        pair_position += 1
    record = {
      "auxiliary_count": auxiliary_count,
      "total_r10_variables": 25 + auxiliary_count,
      "auxiliary_truth_masks": list(masks),
      "coefficient_vector": list(coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "quadratic_nnz": sum(value != 0 for value in pair_values),
      "maximum_interaction_degree": max(degrees, default=0),
      "interaction_degrees": degrees,
      "l1_norm": sum(map(abs, coefficients)),
      "source": str(path), "verified": True,
    }
    key = (auxiliary_count, masks)
    score = (
      record["maximum_absolute_coefficient"], record["nnz"],
      record["l1_norm"], coefficients,
    )
    if key not in unique or score < unique[key][0]:
      unique[key] = score, record

  records = sorted(
    (entry[1] for entry in unique.values()),
    key=lambda record: (
      record["auxiliary_count"], record["maximum_absolute_coefficient"],
      record["nnz"], record["l1_norm"],
    ),
  )
  best_by_count = {}
  for record in records:
    best_by_count.setdefault(str(record["auxiliary_count"]), record)
  output = {
    "format": "cryptoqubo.dyadic-r10-residual-codebooks.v1",
    "exponent": 10,
    "represented_bits_before": 9,
    "residual_truth_code": residual,
    "input_order": ["x0", "x1", "x2", "x3", "x4", "x5", "e"],
    "coefficient_order": (
      "constant, then linears, then lexicographic pairs over "
      "x0..x5,e,a0.."
    ),
    "base_variables_before_residual": 24,
    "record_count": len(records),
    "best_by_auxiliary_count": best_by_count,
    "records": records,
    "scope_note": (
      "Every listed integer QUBO was exhaustively verified on the complete "
      "lifted Boolean cube. Minimality requires an exact UNSAT result at all "
      "smaller auxiliary counts; search timeouts are not lower bounds."
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)

  lines = [
    "# r=10 dyadic residual exact latent-codebook QUBOs",
    "# aux total_vars maxQ nnz qnnz maxDegree L1 masks source",
  ]
  for count in sorted(best_by_count, key=int):
    record = best_by_count[count]
    lines.append(
      f"aux={count} total={record['total_r10_variables']} "
      f"maxQ={record['maximum_absolute_coefficient']} "
      f"nnz={record['nnz']} qnnz={record['quadratic_nnz']} "
      f"maxDegree={record['maximum_interaction_degree']} "
      f"L1={record['l1_norm']} "
      f"masks={tuple(record['auxiliary_truth_masks'])} "
      f"source={record['source']}"
    )
  text_path = args.output.with_suffix(".txt")
  text_temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  text_temporary.write_text("\n".join(lines) + "\n", encoding="utf-8")
  text_temporary.replace(text_path)
  print(json.dumps({
    "record_count": len(records), "best_counts": sorted(map(int, best_by_count)),
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
