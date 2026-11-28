#!/usr/bin/env python3
"""Enumerate fully coupled 4x2 cells once, then test every residual window."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import random
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.run_residual_composite_seed_portfolio import _columns  # noqa: E402
from scripts.search_joint_dyadic_vector_cell import (  # noqa: E402
  exact_cell_separator, exact_quadratic_farkas_core, verify_cell,
)
from scripts.search_joint_vector4_residual_benders import full_windows  # noqa: E402


def _cut_orbit(patterns: tuple[int, ...], words: tuple[int, ...],
               mode: str):
  """Yield sound local-obstruction images under port symmetries."""
  permutations = (
    (tuple(range(4)),) if mode == "none"
    else tuple(itertools.permutations(range(4)))
  )
  swaps = (False,) if mode == "none" else (False, True)
  complements = range(4) if mode == "full" else (0,)
  for permutation in permutations:
    source_to_target = {}
    for target in range(16):
      source = sum(
        ((target >> permutation[index]) & 1) << index
        for index in range(4)
      )
      source_to_target[source] = target
    for swap in swaps:
      for complement in complements:
        transformed = []
        for pattern, word in zip(patterns, words):
          if swap:
            word = ((word & 1) << 1) | ((word >> 1) & 1)
          transformed.append((source_to_target[pattern], word ^ complement))
        yield tuple(sorted(transformed))


def _add_cut_orbit(model, choose, patterns: tuple[int, ...],
                   words: tuple[int, ...], mode: str,
                   seen: set[tuple[tuple[int, int], ...]]) -> int:
  added = 0
  for key in _cut_orbit(patterns, words, mode):
    if key in seen:
      continue
    seen.add(key)
    model.addConstr(sum(choose[pattern, word] for pattern, word in key)
                    <= len(key) - 1)
    added += 1
  return added


def search(target: Path, timeout: float, maximum_iterations: int,
           threads: int, seed: int,
           import_records: tuple[Path, ...] = (),
           cut_orbit: str = "none") -> dict:
  import gurobipy as gp

  source = json.loads(target.read_text(encoding="utf-8"))
  residual = int(source["first_support_gauge_truth_candidates"][0]["truth_code"])
  states = _columns()
  window_names = full_windows()
  window_patterns = tuple(
    tuple(
      sum(((states[name] >> word) & 1) << bit
          for bit, name in enumerate(names))
      for word in range(64)
    )
    for names in window_names
  )

  model = gp.Model(f"shared_vector4_residual_{seed}")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, threads)
  model.Params.Seed = seed
  choose = model.addVars(16, 4, vtype=gp.GRB.BINARY, name="choose")
  for pattern in range(16):
    model.addConstr(gp.quicksum(choose[pattern, word] for word in range(4)) == 1)
  model.addConstr(choose[0, 0] == 1)
  model.addConstr(gp.quicksum(
    (1 << pattern) * choose[pattern, word]
    for pattern in range(16) for word in range(4) if word & 1
  ) <= gp.quicksum(
    (1 << pattern) * choose[pattern, word]
    for pattern in range(16) for word in range(4) if word & 2
  ))
  rng = random.Random(seed)
  objective_weights = {
    (pattern, word): rng.randrange(1, 1000)
    for pattern in range(16) for word in range(4)
  }
  model.setObjective(gp.quicksum(
    objective_weights[pattern, word] * choose[pattern, word]
    for pattern in range(16) for word in range(4)
  ))

  imported_cut_count = 0
  imported_constraint_count = 0
  imported_cell_count = 0
  seen_cut_keys: set[tuple[tuple[int, int], ...]] = set()
  for path in import_records:
    payload = json.loads(path.read_text(encoding="utf-8"))
    for record in payload.get("local_cut_records", []):
      patterns = tuple(map(int, record["patterns"]))
      words = tuple(map(int, record["words"]))
      imported_constraint_count += _add_cut_orbit(
        model, choose, patterns, words, cut_orbit, seen_cut_keys,
      )
      imported_cut_count += 1
    for record in payload.get("local_cell_records", []):
      words = tuple(map(int, record["truth_words"]))
      model.addConstr(gp.quicksum(
        choose[pattern, words[pattern]] for pattern in range(16)
      ) <= 15)
      imported_cell_count += 1

  started = time.monotonic()
  local_cuts = 0
  local_constraints_added = 0
  local_cells = 0
  global_tests = 0
  local_core_histogram: dict[int, int] = {}
  local_cut_records = []
  local_cell_records = []
  result = None
  status = "unknown_timeout"
  for _iteration in range(maximum_iterations):
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if model.SolCount == 0:
      status = "local_master_unsat" if model.Status == gp.GRB.INFEASIBLE else "unknown"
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
      core_words = tuple(words[pattern] for pattern in core)
      local_constraints_added += _add_cut_orbit(
        model, choose, core, core_words, cut_orbit, seen_cut_keys,
      )
      local_cut_records.append({
        "patterns": list(core), "words": list(core_words),
      })
      local_cuts += 1
      local_core_histogram[len(core)] = local_core_histogram.get(len(core), 0) + 1
      continue

    verify_cell(words, local_coefficients, 4, 2)
    local_cells += 1
    local_cell_records.append({
      "truth_words": list(words), "coefficients": list(local_coefficients),
      "max_abs_coefficient": max(map(abs, local_coefficients)),
      "nnz": sum(value != 0 for value in local_coefficients),
    })
    for window_index, patterns in enumerate(window_patterns):
      global_tests += 1
      global_words = tuple(
        ((residual >> word) & 1) | (words[patterns[word]] << 1)
        for word in range(64)
      )
      global_coefficients = exact_cell_separator(global_words, 6, 3)
      if global_coefficients is None:
        continue
      verify_cell(global_words, global_coefficients, 6, 3)
      status = "sat"
      result = {
        "state_window_index": window_index,
        "state_window": list(window_names[window_index]),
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
    if result is not None:
      break
    # This exact local map failed every window; retain all learned local cuts
    # and exclude only this map before enumerating the next local cell.
    model.addConstr(gp.quicksum(
      choose[pattern, words[pattern]] for pattern in range(16)
    ) <= 15)

  return {
    "format": "cryptoqubo.shared-vector4-residual-benders.v1",
    "target": str(target), "seed": seed, "window_count": len(window_names),
    "status": status, "verified": status == "sat",
    "local_farkas_cuts": local_cuts,
    "cut_orbit": cut_orbit,
    "local_constraints_added": local_constraints_added,
    "imported_local_cut_count": imported_cut_count,
    "imported_local_constraint_count": imported_constraint_count,
    "imported_local_cell_count": imported_cell_count,
    "local_core_size_histogram": local_core_histogram,
    "local_cut_records": local_cut_records,
    "local_cell_records": local_cell_records,
    "local_cells_enumerated": local_cells, "global_tests": global_tests,
    "result": result, "elapsed_seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("target", type=Path)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--maximum-iterations", type=int, default=1_000_000)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--import-record", type=Path, action="append", default=[])
  parser.add_argument(
    "--cut-orbit", choices=("none", "input-swap", "full"), default="none",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.target, args.timeout, args.maximum_iterations, args.threads, args.seed,
    tuple(args.import_record), args.cut_orbit,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "local_farkas_cuts", "local_cells_enumerated",
    "global_tests", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
