#!/usr/bin/env python3
"""Build and verify the 14-auxiliary six-bit square-window QUBO."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.global_exposure_qubo import (
  synthesize_fixed_witness_qubo,
  verify_fixed_witness_qubo,
)
from compiler.square_window_composition import (
  SquareWindowFactor,
  compose_square_window_factors,
  verify_square_window_composition,
)
from compiler.square_window_qubo import (
  make_square_window_relation,
  schoolbook_square_auxiliaries,
  square_window_candidate_columns,
)


def _factor(
  start: int,
  stop: int,
  *,
  x_bits: int,
  carry_in_bits: int,
  carry_out_bits: int,
  witnesses: tuple[str, ...],
  bindings: tuple[str, ...],
  time_limit: float,
  minimize_l1: bool,
) -> SquareWindowFactor:
  relation = make_square_window_relation(
    6,
    start,
    stop,
    x_bits=x_bits,
    carry_in_bits=carry_in_bits,
    carry_out_bits=carry_out_bits,
  )
  bank = dict(square_window_candidate_columns(relation))
  columns = tuple(bank[name] for name in witnesses)
  encoding = synthesize_fixed_witness_qubo(
    relation.table,
    relation.input_count,
    columns,
    time_limit=time_limit,
    maximum_iterations=1000,
    cut_batch_size=4096,
    eager_constraints=True,
    minimize_l1=minimize_l1,
  )
  if encoding.status != "sat":
    raise RuntimeError(
      f"window [{start}, {stop}) failed: {encoding.status}: "
      f"{encoding.message}"
    )
  valid, message = verify_fixed_witness_qubo(relation.table, encoding)
  if not valid:
    raise RuntimeError(f"window [{start}, {stop}) failed verification: {message}")
  witness_bindings = tuple(
    f"w{start}_{stop}_{index}" for index in range(len(witnesses))
  )
  return SquareWindowFactor(
    relation, encoding, witnesses, bindings + witness_bindings
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--time-limit",
    type=float,
    default=240,
    help="per-window Gurobi limit (default: 240 seconds)",
  )
  parser.add_argument(
    "--output",
    type=Path,
    default=Path(
      "research_results/binary_square/"
      "width6_window_composition_14aux.json"
    ),
  )
  args = parser.parse_args()

  factors = (
    _factor(
      0, 4,
      x_bits=3,
      carry_in_bits=0,
      carry_out_bits=1,
      witnesses=(),
      bindings=(
        "x0", "x1", "x2",
        "y0", "y1", "y2", "y3",
        "carry4",
      ),
      time_limit=args.time_limit,
      minimize_l1=True,
    ),
    _factor(
      4, 6,
      x_bits=5,
      carry_in_bits=1,
      carry_out_bits=2,
      witnesses=("x0*x3", "x0*x4", "x1*x3"),
      bindings=(
        "x0", "x1", "x2", "x3", "x4",
        "carry4",
        "y4", "y5",
        "carry6_0", "carry6_1",
      ),
      time_limit=args.time_limit,
      minimize_l1=True,
    ),
    _factor(
      6, 10,
      x_bits=6,
      carry_in_bits=2,
      carry_out_bits=1,
      witnesses=(
        "x1*x4", "x2*x3", "x1*x5", "x2*x4",
        "x2*x5", "x3*x4", "x3*x5",
      ),
      bindings=(
        "x0", "x1", "x2", "x3", "x4", "x5",
        "carry6_0", "carry6_1",
        "y6", "y7", "y8", "y9",
        "carry10",
      ),
      time_limit=args.time_limit,
      minimize_l1=False,
    ),
    _factor(
      10, 12,
      x_bits=6,
      carry_in_bits=1,
      carry_out_bits=0,
      witnesses=(),
      bindings=(
        "x0", "x1", "x2", "x3", "x4", "x5",
        "carry10",
        "y10", "y11",
      ),
      time_limit=args.time_limit,
      minimize_l1=True,
    ),
  )
  composed = compose_square_window_factors(6, factors)
  valid, message = verify_square_window_composition(6, factors)
  if not valid:
    raise RuntimeError(message)
  baseline = schoolbook_square_auxiliaries(6)
  if composed.auxiliary_variables >= baseline:
    raise RuntimeError("window composition did not beat schoolbook")

  payload = {
    "format": "cryptoqubo.composed-square-window-qubo",
    "relation": "unsigned-binary-square",
    "width": 6,
    "status": "sat",
    "verification": message,
    "construction": "four exact consecutive-column windows",
    "variables": composed.variables,
    "semantic_variables": composed.semantic_variables,
    "auxiliary_variables": composed.auxiliary_variables,
    "schoolbook_auxiliary_variables": baseline,
    "auxiliary_reduction": baseline - composed.auxiliary_variables,
    "maximum_absolute_coefficient": (
      composed.maximum_absolute_coefficient
    ),
    "nonzero_coefficients": composed.nonzero_coefficients,
    "coefficients": composed.coefficients,
    "factors": [
      {
        "start": factor.relation.start,
        "stop": factor.relation.stop,
        "x_bits": factor.relation.x_bits,
        "carry_in_bits": factor.relation.carry_in_bits,
        "carry_out_bits": factor.relation.carry_out_bits,
        "variable_names": factor.relation.variable_names,
        "global_bindings": factor.global_bindings,
        "auxiliary_labels": factor.auxiliary_labels,
        # The structural expressions in auxiliary_labels deterministically
        # regenerate the witness columns; storing the full truth columns would
        # make this compact certificate tens of thousands of lines longer.
        "coefficients": factor.encoding.coefficients,
        "metrics": {
          "auxiliary_variables": factor.encoding.auxiliary_count,
          "maximum_absolute_coefficient": max(
            map(abs, factor.encoding.coefficients)
          ),
          "nonzero_coefficients": sum(
            value != 0 for value in factor.encoding.coefficients
          ),
        },
      }
      for factor in factors
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    key: payload[key] for key in (
      "status",
      "width",
      "semantic_variables",
      "auxiliary_variables",
      "schoolbook_auxiliary_variables",
      "auxiliary_reduction",
      "maximum_absolute_coefficient",
      "nonzero_coefficients",
      "verification",
    )
  }, indent=2))
  print(args.output)


if __name__ == "__main__":
  main()
