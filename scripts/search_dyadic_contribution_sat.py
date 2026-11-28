#!/usr/bin/env python3
"""Exact SAT/LP synthesis of one latent bit for the r=10 contribution code."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.bool_qubo_synthesis import sat_ideal_qubo_encoding  # noqa: E402
from scripts.search_dyadic_contribution_codebook import _target  # noqa: E402


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--maximum-iterations", type=int)
  parser.add_argument("--no-minimize-conflicts", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  table, _codes, _seeds, offset, inputs, _states = _target()

  def predicate(*bits):
    word = sum(int(bit) << (len(bits) - 1 - index)
               for index, bit in enumerate(bits))
    return table[word]

  result = sat_ideal_qubo_encoding(
    predicate, 13, 1, timeout=args.timeout,
    max_sat_iterations=args.maximum_iterations,
    minimize_conflicts=not args.no_minimize_conflicts,
    integer_coefficients=True,
  )
  payload = {
    "format": "cryptoqubo.dyadic-contribution-sat.v1",
    "status": result.status,
    "verified": result.status == "sat" and bool(result.coefficients_integral),
    "total_radix_variables": 23,
    "decoder_offset": offset,
    "decoder_input_weights": [signal.weight for signal in inputs],
    "decoder_state_weights": [512, 256, 128, 64, 0],
    "coefficients": list(result.coefficients) if result.coefficients else None,
    "auxiliary_truth_masks": list(result.substitutions or ()),
    "maximum_absolute_coefficient": (
      max(map(abs, result.coefficients)) if result.coefficients else None
    ),
    "nnz": (sum(value != 0 for value in result.coefficients)
            if result.coefficients else None),
    "sat_variables": result.sat_variables,
    "sat_iterations": result.sat_iterations,
    "lp_checks": result.lp_checks,
    "conflict_count": len(result.conflicts),
    "clause_count": len(result.cnf),
    "elapsed_seconds": result.elapsed_seconds,
    "message": result.message,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_radix_variables",
    "maximum_absolute_coefficient", "nnz", "sat_iterations",
    "lp_checks", "conflict_count", "elapsed_seconds", "message",
  )}))


if __name__ == "__main__":
  main()
