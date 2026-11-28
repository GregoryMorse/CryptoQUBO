#!/usr/bin/env python3
"""SAT/Farkas search for an unrestricted square-window witness codebook."""

from __future__ import annotations

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multibit_refinement_cegar_qubo import (
  MultiBitRefinementConflict,
  synthesize_multibit_refinement_qubo,
)
from compiler.square_window_qubo import make_square_window_relation


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("width", type=int)
  parser.add_argument("start", type=int)
  parser.add_argument("stop", type=int)
  parser.add_argument("--x-bits", type=int)
  parser.add_argument("--carry-in-bits", type=int, default=0)
  parser.add_argument("--carry-out-bits", type=int, default=0)
  parser.add_argument("--free-bits", type=int, default=1)
  parser.add_argument(
    "--partition",
    choices=("row", "input-state", "x"),
    default="input-state",
  )
  parser.add_argument("--time-limit", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=100_000)
  parser.add_argument("--cut-batch-size", type=int, default=4096)
  parser.add_argument(
    "--progress-every",
    type=int,
    default=100,
    help="print every Nth refinement conflict (default: 100)",
  )
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  relation = make_square_window_relation(
    args.width,
    args.start,
    args.stop,
    x_bits=args.x_bits,
    carry_in_bits=args.carry_in_bits,
    carry_out_bits=args.carry_out_bits,
  )
  if args.partition == "row":
    partition = None
  elif args.partition == "x":
    partition = tuple(value for value, *_rest in relation.row_values)
  else:
    partition = tuple(
      (value, carry_in)
      for value, carry_in, _output, _carry_out, _reachable
      in relation.row_values
    )

  inherited = ()
  if args.resume is not None:
    payload = json.loads(args.resume.read_text(encoding="utf-8"))
    inherited = tuple(
      MultiBitRefinementConflict(
        tuple(
          (int(row), int(label)) for row, label in item["choices"]
        ),
        tuple(int(row) for row in item["lower_rows"]),
      )
      for item in payload.get("conflicts", ())
    )

  def report(event: str, details: dict[str, int | float]) -> None:
    iteration = int(details.get("sat_iteration", 0))
    if (
      event != "refinement-conflict"
      or iteration <= 3
      or iteration % args.progress_every == 0
    ):
      print(json.dumps({"event": event, **details}), flush=True)

  result = synthesize_multibit_refinement_qubo(
    relation.table,
    relation.input_count,
    (),
    args.free_bits,
    refinement_partition=partition,
    initial_conflicts=inherited,
    time_limit=args.time_limit,
    maximum_iterations=args.maximum_iterations,
    cut_batch_size=args.cut_batch_size,
    progress=report,
  )
  supports = tuple(
    tuple(index for index, bit in enumerate(column) if bit)
    for column in result.refinement_columns
  )
  payload: dict[str, object] = {
    "format": "cryptoqubo.square-window-refinement",
    "relation": {
      "width": relation.width,
      "start": relation.start,
      "stop": relation.stop,
      "x_bits": relation.x_bits,
      "carry_in_bits": relation.carry_in_bits,
      "carry_out_bits": relation.carry_out_bits,
      "input_count": relation.input_count,
      "true_rows": sum(relation.table),
    },
    "free_bits": args.free_bits,
    "partition": args.partition,
    "status": result.status,
    "sat_iterations": result.sat_iterations,
    "coefficient_checks": result.coefficient_checks,
    "lower_rows": result.lower_rows,
    "seconds": result.elapsed,
    "message": result.message,
    "conflicts": [asdict(conflict) for conflict in result.conflicts],
    "refinement_supports": supports,
  }
  if result.encoding is not None and result.encoding.coefficients is not None:
    coefficients = tuple(map(int, result.encoding.coefficients))
    payload["coefficients"] = coefficients
    payload["metrics"] = {
      "auxiliary_variables": args.free_bits,
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
    }

  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is None:
    print(rendered, end="")
  else:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(args.output)


if __name__ == "__main__":
  main()
