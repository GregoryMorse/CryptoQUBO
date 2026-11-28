#!/usr/bin/env python3
"""Logic-Benders synthesis over all affine residual gauges and companions."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, exact_quadratic_farkas_core,
)


def _companion_orbit(words: tuple[int, ...], companions: int):
  for permutation in itertools.permutations(range(companions)):
    for complement in range(1 << companions):
      transformed = []
      for word in words:
        result = word & 1
        for target, source in enumerate(permutation):
          bit = ((word >> (1 + source)) & 1) ^ ((complement >> target) & 1)
          result |= bit << (1 + target)
        transformed.append(result)
      yield tuple(transformed)


def search(
    residual_path: Path,
    companions: int,
    timeout: float,
    threads: int,
    maximum_iterations: int,
) -> dict:
  source = json.loads(residual_path.read_text(encoding="utf-8"))
  gauges = source["first_support_gauge_truth_candidates"]
  support = source["supports"][0]
  input_count = len(support["input_indices"])
  patterns = 1 << input_count
  output_count = 1 + companions
  output_words = 1 << output_count
  if not gauges:
    raise ValueError("residual artifact has no enumerated gauge family")

  import gurobipy as gp

  model = gp.Model("targeted_residual_cell_benders")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, threads)
  model.Params.MIPFocus = 1
  model.Params.Seed = 20260818
  gauge = model.addVars(len(gauges), vtype=gp.GRB.BINARY, name="gauge")
  choose = model.addVars(
    patterns, output_words, vtype=gp.GRB.BINARY, name="choose",
  )
  model.addConstr(gp.quicksum(gauge.values()) == 1)
  for pattern in range(patterns):
    model.addConstr(gp.quicksum(
      choose[pattern, word] for word in range(output_words)
    ) == 1)
    model.addConstr(gp.quicksum(
      choose[pattern, word] for word in range(output_words) if word & 1
    ) == gp.quicksum(
      gauge[index] for index, record in enumerate(gauges)
      if (int(record["truth_code"]) >> pattern) & 1
    ))
  for bit in range(1, output_count):
    model.addConstr(gp.quicksum(
      choose[0, word] for word in range(output_words)
      if (word >> bit) & 1
    ) == 0)
    model.addConstr(gp.quicksum(
      choose[pattern, word]
      for pattern in range(patterns)
      for word in range(output_words) if (word >> bit) & 1
    ) >= 1)
  for bit in range(1, output_count - 1):
    model.addConstr(gp.quicksum(
      (pattern + 1) * choose[pattern, word]
      for pattern in range(patterns)
      for word in range(output_words) if (word >> bit) & 1
    ) <= gp.quicksum(
      (pattern + 1) * choose[pattern, word]
      for pattern in range(patterns)
      for word in range(output_words) if (word >> (bit + 1)) & 1
    ))
  gauge[0].Start = 1

  started = time.monotonic()
  decisions = []
  result = None
  master_unsat = False
  for iteration in range(maximum_iterations):
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    model.Params.TimeLimit = max(0.01, remaining)
    model.setObjective(0.0)
    model.optimize()
    if model.SolCount == 0:
      master_unsat = model.Status == gp.GRB.INFEASIBLE
      break
    words = tuple(
      max(range(output_words), key=lambda word: choose[pattern, word].X)
      for pattern in range(patterns)
    )
    selected_gauge = max(
      range(len(gauges)), key=lambda index: gauge[index].X,
    )
    coefficients = exact_cell_separator(words, input_count, output_count)
    if coefficients is not None:
      result = {
        "support": support,
        "selected_gauge_index": selected_gauge,
        "selected_gauge": gauges[selected_gauge],
        "truth_words": list(words),
        "coefficient_vector": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "l1_norm": sum(map(abs, coefficients)),
      }
      break
    try:
      core = exact_quadratic_farkas_core(words, input_count, output_count)
      core_kind = "exact_farkas"
    except AssertionError:
      # Floating HiGHS duals can occasionally resist exact rationalization.
      # The complete selected truth table is still an exact, sound no-good;
      # never use an uncertified approximate core as a cut.
      core = tuple(range(patterns))
      core_kind = "exact_full_nogood"
    orbit = set(_companion_orbit(words, companions))
    decisions.append({
      "iteration": iteration,
      "gauge_index": selected_gauge,
      "core_size": len(core),
      "core_kind": core_kind,
      "orbit_size": len(orbit),
    })
    for transformed in orbit:
      model.addConstr(gp.quicksum(
        choose[pattern, transformed[pattern]] for pattern in core
      ) <= len(core) - 1)

  return {
    "format": "cryptoqubo.targeted-residual-cell-benders.v1",
    "status": "sat" if result else (
      "master_unsat" if master_unsat else "unknown"
    ),
    "verified": result is not None,
    "residual_source": str(residual_path),
    "gauge_count": len(gauges),
    "input_count": input_count,
    "companion_count": companions,
    "completed_iterations": len(decisions),
    "maximum_iterations": maximum_iterations,
    "seconds": time.monotonic() - started,
    "decisions": decisions,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--residual", type=Path, required=True)
  parser.add_argument("--companions", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=900.0)
  parser.add_argument("--threads", type=int, default=8)
  parser.add_argument("--maximum-iterations", type=int, default=10000)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.residual, args.companions, args.timeout, args.threads,
    args.maximum_iterations,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "companion_count", "completed_iterations",
    "seconds",
  )}))


if __name__ == "__main__":
  main()
