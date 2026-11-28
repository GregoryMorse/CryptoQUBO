#!/usr/bin/env python3
"""Exhaustively search radius-1/2 coefficient repairs of a partial QUBO."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_basis_pair_catalog import relation_rows, verify
from scripts.search_p23_compact_maxq2_radices import make_features


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input", type=Path)
  parser.add_argument("--radius", type=int, choices=(1, 2), default=2)
  parser.add_argument(
    "--enumerate-complete-neighbors", action="store_true",
    help=(
      "continue after a complete starting certificate and census distinct "
      "zero charts instead of stopping at the first complete neighbor"
    ),
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = json.loads(args.input.read_text(encoding="utf-8"))
  modulus = int(payload["modulus"])
  left = tuple(map(int, payload["left_basis"]))
  right = tuple(map(int, payload["right_basis"]))
  q = np.asarray(payload["coefficients"], dtype=np.int16)
  bits, features = make_features(len(left) + len(right))
  features = features.astype(np.int16)
  valid_rows, groups = relation_rows(
    modulus, left, right, "product", 1, bits,
  )
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  energies = features @ q

  def covered(candidate_energies):
    return sum(int(np.any(candidate_energies[group] == 0)) for group in groups)

  best_q = q.copy()
  best_energies = energies.copy()
  best_score = covered(energies)
  tested = feasible = 0
  zero_chart_hashes = {}

  def zero_chart_digest(candidate_energies):
    return hashlib.sha256(
      np.packbits(candidate_energies == 0).tobytes()
    ).hexdigest()

  if best_score == len(groups):
    zero_chart_hashes[zero_chart_digest(energies)] = {
      "indices": [], "deltas": [],
      "zero_rows": int(np.count_nonzero(energies == 0)),
    }
  choices = [
    tuple(value - int(q[index]) for value in range(-2, 3)
          if value != int(q[index]))
    for index in range(len(q))
  ]
  for size in range(1, args.radius + 1):
    for indices in itertools.combinations(range(len(q)), size):
      columns = features[:, indices]
      for deltas in itertools.product(*(choices[index] for index in indices)):
        tested += 1
        candidate_energies = energies + columns @ np.asarray(deltas, dtype=np.int16)
        if np.any(candidate_energies[valid_mask] < 0):
          continue
        if np.any(candidate_energies[~valid_mask] < 1):
          continue
        feasible += 1
        score = covered(candidate_energies)
        if score == len(groups):
          zero_chart_hashes.setdefault(
            zero_chart_digest(candidate_energies),
            {
              "indices": list(indices),
              "deltas": list(map(int, deltas)),
              "zero_rows": int(np.count_nonzero(candidate_energies == 0)),
            },
          )
        if score > best_score:
          best_score = score
          best_energies = candidate_energies.copy()
          best_q = q.copy()
          for index, delta in zip(indices, deltas):
            best_q[index] += delta
          print(f"covered={best_score}/{len(groups)} indices={indices} "
                f"deltas={deltas}", flush=True)
          if (
              best_score == len(groups)
              and not args.enumerate_complete_neighbors
          ):
            assert verify(features, valid_rows, groups, best_q)
            break
      if (
          best_score == len(groups)
          and not args.enumerate_complete_neighbors
      ):
        break
    if (
        best_score == len(groups)
        and not args.enumerate_complete_neighbors
    ):
      break
  result = {
    **{key: value for key, value in payload.items() if key != "coefficients"},
    "status": "sat" if best_score == len(groups) else "partial",
    "coefficients": list(map(int, best_q)),
    "covered_fibers": best_score,
    "total_fibers": len(groups),
    "missing_fibers": len(groups) - best_score,
    "neighborhood_radius": args.radius,
    "neighbors_tested": tested,
    "globally_feasible_neighbors": feasible,
    "distinct_complete_zero_charts": len(zero_chart_hashes),
    "complete_zero_chart_representatives": list(zero_chart_hashes.values()),
    "verified": bool(best_score == len(groups)),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(result, indent=2))


if __name__ == "__main__":
  main()
