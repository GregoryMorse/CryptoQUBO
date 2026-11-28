#!/usr/bin/env python3
"""Jointly synthesize a local 4x2 cell and its dyadic residual closure."""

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

from scripts.run_residual_composite_seed_portfolio import _columns  # noqa: E402
from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, exact_quadratic_farkas_core, verify_cell,
)


def full_windows() -> tuple[tuple[str, ...], ...]:
  states = _columns()
  result = []
  for names in itertools.combinations(tuple(states), 4):
    patterns = {
      sum(((states[name] >> word) & 1) << bit
          for bit, name in enumerate(names))
      for word in range(64)
    }
    if len(patterns) == 16:
      result.append(names)
  return tuple(result)


def search(target: Path, window_index: int, timeout: float,
           maximum_iterations: int, threads: int) -> dict:
  import gurobipy as gp

  source = json.loads(target.read_text(encoding="utf-8"))
  residual = int(source["first_support_gauge_truth_candidates"][0]["truth_code"])
  states = _columns()
  windows = full_windows()
  names = windows[window_index]
  selected = tuple(states[name] for name in names)
  local_pattern = tuple(
    sum(((column >> word) & 1) << bit
        for bit, column in enumerate(selected))
    for word in range(64)
  )

  model = gp.Model(f"joint_vector4_residual_{window_index}")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, threads)
  choose = model.addVars(16, 4, vtype=gp.GRB.BINARY, name="choose")
  for pattern in range(16):
    model.addConstr(gp.quicksum(choose[pattern, word] for word in range(4)) == 1)
  model.addConstr(choose[0, 0] == 1)  # safe output-complement gauge
  # Safe output-swap gauge using the two 16-bit truth codes lexicographically.
  model.addConstr(gp.quicksum(
    (1 << pattern) * choose[pattern, word]
    for pattern in range(16) for word in range(4) if word & 1
  ) <= gp.quicksum(
    (1 << pattern) * choose[pattern, word]
    for pattern in range(16) for word in range(4) if word & 2
  ))

  started = time.monotonic()
  decisions = []
  result = None
  status = "unknown_timeout"
  for iteration in range(maximum_iterations):
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    model.Params.TimeLimit = max(0.01, remaining)
    model.setObjective(0.0)
    model.optimize()
    if model.SolCount == 0:
      status = "master_unsat" if model.Status == gp.GRB.INFEASIBLE else "unknown"
      break
    words = tuple(
      max(range(4), key=lambda word: choose[pattern, word].X)
      for pattern in range(16)
    )

    local_coefficients = exact_cell_separator(words, 4, 2)
    if local_coefficients is None:
      try:
        core = exact_quadratic_farkas_core(words, 4, 2)
      except AssertionError:
        status = "unknown_uncertified_local_core"
        break
      model.addConstr(gp.quicksum(
        choose[pattern, words[pattern]] for pattern in core
      ) <= len(core) - 1)
      decisions.append({"oracle": "local", "core_size": len(core)})
      continue

    global_words = tuple(
      ((residual >> word) & 1) | (words[local_pattern[word]] << 1)
      for word in range(64)
    )
    global_coefficients = exact_cell_separator(global_words, 6, 3)
    if global_coefficients is None:
      try:
        global_core = exact_quadratic_farkas_core(global_words, 6, 3)
      except AssertionError:
        status = "unknown_uncertified_global_core"
        break
      core = tuple(sorted({local_pattern[word] for word in global_core}))
      model.addConstr(gp.quicksum(
        choose[pattern, words[pattern]] for pattern in core
      ) <= len(core) - 1)
      decisions.append({
        "oracle": "global", "global_core_size": len(global_core),
        "core_size": len(core),
      })
      continue

    verify_cell(words, local_coefficients, 4, 2)
    verify_cell(global_words, global_coefficients, 6, 3)
    status = "sat"
    result = {
      "local_truth_words": list(words),
      "local_coefficients": list(local_coefficients),
      "global_truth_words": list(global_words),
      "global_coefficients": list(global_coefficients),
      "local_max_abs_coefficient": max(map(abs, local_coefficients)),
      "global_max_abs_coefficient": max(map(abs, global_coefficients)),
      "local_nnz": sum(value != 0 for value in local_coefficients),
      "global_nnz": sum(value != 0 for value in global_coefficients),
    }
    break

  return {
    "format": "cryptoqubo.joint-vector4-residual-benders.v1",
    "target": str(target), "window_index": window_index,
    "window_count": len(windows), "state_window": list(names),
    "status": status, "verified": status == "sat",
    "completed_iterations": len(decisions),
    "maximum_iterations": maximum_iterations,
    "local_cuts": sum(item["oracle"] == "local" for item in decisions),
    "global_cuts": sum(item["oracle"] == "global" for item in decisions),
    "decisions": decisions, "result": result,
    "elapsed_seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("--window-index", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--maximum-iterations", type=int, default=100000)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  windows = full_windows()
  if not 0 <= args.window_index < len(windows):
    parser.error(f"--window-index must be in [0,{len(windows)})")
  payload = search(
    args.target, args.window_index, args.timeout,
    args.maximum_iterations, args.threads,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "window_index": args.window_index, "status": payload["status"],
    "iterations": payload["completed_iterations"],
    "seconds": payload["elapsed_seconds"],
  }))


if __name__ == "__main__":
  main()
