#!/usr/bin/env python3
"""Synthesize companions for a fixed dyadic residual truth coordinate.

The first output bit is fixed to the extracted lift obstruction.  Remaining
outputs are chosen jointly with a quadratic separator, producing a genuinely
new multi-output technology cell rather than enumerating the old catalog.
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

from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, feature_row,
)


def search(
    residual_path: Path,
    support_index: int,
    companion_count: int,
    coefficient_bound: int,
    timeout: float,
    threads: int,
    all_gauges: bool = False,
) -> dict:
  source = json.loads(residual_path.read_text(encoding="utf-8"))
  support = source["supports"][support_index]
  primary = tuple(map(int, support["truth_words"]))
  input_count = (len(primary) - 1).bit_length()
  if len(primary) != 1 << input_count or any(bit not in (0, 1) for bit in primary):
    raise ValueError("support truth table is not a complete Boolean function")
  output_count = 1 + companion_count
  output_words = 1 << output_count

  import gurobipy as gp

  model = gp.Model("targeted_dyadic_residual_vector_cell")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, threads)
  model.Params.TimeLimit = max(0.0, timeout)
  model.Params.MIPFocus = 1
  model.Params.Seed = 20260818
  choose = model.addVars(
    len(primary), output_words, vtype=gp.GRB.BINARY, name="choose",
  )
  gauge_candidates = (
    source.get("first_support_gauge_truth_candidates", [])
    if all_gauges and support_index == 0 else []
  )
  gauge_choice = None
  if gauge_candidates:
    gauge_choice = model.addVars(
      len(gauge_candidates), vtype=gp.GRB.BINARY, name="gauge_choice",
    )
    model.addConstr(gp.quicksum(gauge_choice.values()) == 1)
  for pattern, primary_bit in enumerate(primary):
    model.addConstr(gp.quicksum(
      choose[pattern, word] for word in range(output_words)
    ) == 1)
    primary_one = gp.quicksum(
      choose[pattern, word] for word in range(output_words) if word & 1
    )
    if gauge_choice is None:
      model.addConstr(primary_one == primary_bit)
    else:
      model.addConstr(primary_one == gp.quicksum(
        gauge_choice[index]
        for index, record in enumerate(gauge_candidates)
        if (int(record["truth_code"]) >> pattern) & 1
      ))

  # Companion complements and permutations are free gauges.  Fix complements
  # at input zero and order their packed truth codes lexicographically.
  for bit in range(1, output_count):
    model.addConstr(gp.quicksum(
      choose[0, word] for word in range(output_words)
      if (word >> bit) & 1
    ) == 0)
    model.addConstr(gp.quicksum(
      choose[pattern, word]
      for pattern in range(len(primary))
      for word in range(output_words) if (word >> bit) & 1
    ) >= 1)
  for bit in range(1, output_count - 1):
    model.addConstr(gp.quicksum(
      (pattern + 1) * choose[pattern, word]
      for pattern in range(len(primary))
      for word in range(output_words) if (word >> bit) & 1
    ) <= gp.quicksum(
      (pattern + 1) * choose[pattern, word]
      for pattern in range(len(primary))
      for word in range(output_words) if (word >> (bit + 1)) & 1
    ))

  feature_count = len(feature_row((0,) * (input_count + output_count)))
  q = model.addVars(
    feature_count, lb=-coefficient_bound, ub=coefficient_bound,
    vtype=gp.GRB.CONTINUOUS, name="q",
  )
  for pattern in range(len(primary)):
    input_bits = tuple((pattern >> bit) & 1 for bit in range(input_count))
    for word in range(output_words):
      output_bits = tuple((word >> bit) & 1 for bit in range(output_count))
      features = feature_row((*input_bits, *output_bits))
      energy = gp.quicksum(
        feature * q[index]
        for index, feature in enumerate(features) if feature
      )
      model.addGenConstrIndicator(
        choose[pattern, word], True, energy == 0,
      )
      model.addGenConstrIndicator(
        choose[pattern, word], False, energy >= 1,
      )

  model.setObjective(0.0)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  result = None
  if model.SolCount:
    words = tuple(
      max(range(output_words), key=lambda word: choose[pattern, word].X)
      for pattern in range(len(primary))
    )
    selected_gauge = None
    expected_primary = primary
    if gauge_choice is not None:
      selected_index = max(
        range(len(gauge_candidates)), key=lambda index: gauge_choice[index].X,
      )
      selected_gauge = gauge_candidates[selected_index]
      expected_primary = tuple(
        (int(selected_gauge["truth_code"]) >> pattern) & 1
        for pattern in range(len(primary))
      )
    if any((word & 1) != bit for word, bit in zip(words, expected_primary)):
      raise AssertionError("solver changed the selected residual output")
    coefficients = exact_cell_separator(words, input_count, output_count)
    if coefficients is None:
      raise AssertionError("MILP incumbent failed exact separator recovery")
    result = {
      "input_indices": support["input_indices"],
      "input_names": support["input_names"],
      "gauge_solution_bits": int(
        selected_gauge["gauge_solution_bits"]
        if selected_gauge is not None else support["gauge_solution_bits"]
      ),
      "selected_gauge": selected_gauge,
      "truth_words": list(words),
      "coefficient_vector": list(coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "l1_norm": sum(map(abs, coefficients)),
    }
  return {
    "format": "cryptoqubo.targeted-dyadic-residual-vector-cell.v1",
    "status": "sat" if result else (
      "unsat_within_bound" if model.Status == gp.GRB.INFEASIBLE else "unknown"
    ),
    "verified": result is not None,
    "residual_source": str(residual_path),
    "support_index": support_index,
    "input_count": input_count,
    "companion_count": companion_count,
    "output_count": output_count,
    "coefficient_bound": coefficient_bound,
    "all_gauges": bool(gauge_choice is not None),
    "gauge_candidate_count": len(gauge_candidates) if gauge_candidates else 1,
    "solver_status": int(model.Status),
    "solver_nodes": float(model.NodeCount),
    "solver_bound": float(model.ObjBound) if model.SolCount else None,
    "seconds": elapsed,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--residual", type=Path, required=True)
  parser.add_argument("--support-index", type=int, default=0)
  parser.add_argument("--companions", type=int, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=256)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--all-gauges", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.residual, args.support_index, args.companions,
    args.coefficient_bound, args.timeout, args.threads,
    args.all_gauges,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "support_index", "companion_count",
    "coefficient_bound", "solver_nodes", "seconds",
  )}))


if __name__ == "__main__":
  main()
