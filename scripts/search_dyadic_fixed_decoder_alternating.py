#!/usr/bin/env python3
"""Alternating soft-margin search over one affine dyadic decoder's fibers."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import random
import sys
import time

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_fixed_decoder_grouped_integer import _relation_problem  # noqa: E402
from scripts.search_dyadic_fixed_decoder_transversal import _decoder_labels, _oracle  # noqa: E402


def search(decoder: dict, timeout: float, iterations: int, threads: int,
           seed: int, perturb_groups: int, top_k: int,
           reweighted_slacks: bool = False,
           lock_zero_fibers: bool = False) -> dict:
  import gurobipy as gp
  from gurobipy import GRB

  started = time.monotonic()
  deadline = started + timeout
  generator = random.Random(seed)
  state_count = len(decoder["state_weights"])
  bits, features, packed, targets, built_in_warm = _relation_problem(state_count)
  labels = _decoder_labels(
    int(decoder["offset"]), tuple(map(int, decoder["input_weights"])),
    tuple(map(int, decoder["state_weights"])), packed, targets,
  )
  margins = np.ones(len(bits), dtype=np.float64)
  for row, valid in enumerate(labels):
    for word in valid:
      margins[(packed[row] << state_count) | word] = 0.0

  supplied = decoder.get("state_words", built_in_warm)
  if supplied is not None and len(supplied) == len(labels) and all(
      int(word) in labels[row] for row, word in enumerate(supplied)):
    selected = [int(word) for word in supplied]
  else:
    selected = [generator.choice(valid) for valid in labels]

  model = gp.Model("dyadic-fixed-decoder-alternating")
  model.Params.OutputFlag = 0
  model.Params.Method = 1
  model.Params.LPWarmStart = 2
  model.Params.Presolve = 0
  model.Params.NumericFocus = 1
  model.Params.Threads = max(1, threads)
  q = model.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  absolute = model.addMVar(features.shape[1], lb=0, name="abs_q")
  model.addConstr(absolute >= q)
  model.addConstr(absolute >= -q)
  slack = model.addMVar(len(labels), lb=0, ub=features.shape[1] + 1,
                        name="selected_slack")
  model.addMConstr(features, q, GRB.GREATER_EQUAL, margins, name="global")
  slack_weights = np.asarray([
    2.0 ** generator.uniform(-4.0, 4.0) if reweighted_slacks else 1.0
    for _row in labels
  ])

  def set_objective():
    model.setObjective(
      gp.quicksum(float(slack_weights[row]) * slack[row]
                  for row in range(len(labels)))
      + 1e-9 * absolute.sum(), GRB.MINIMIZE,
    )

  set_objective()

  selected_constraints = []
  locked_constraints = []
  locked = {}
  seen = {}
  history = []
  result = None
  termination = "time/iteration bound"
  best = None
  for iteration in range(1, iterations + 1):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
      break
    for constraint in selected_constraints:
      model.remove(constraint)
    model.update()
    selected_constraints = []
    for row, word in enumerate(selected):
      index = (packed[row] << state_count) | word
      raw = np.asarray(features[index].toarray()).reshape(-1)
      selected_constraints.append(model.addConstr(
        gp.quicksum(int(value) * q[position]
                    for position, value in enumerate(raw) if value)
        <= slack[row], name=f"selected_{row}_{iteration}",
      ))
    model.Params.TimeLimit = max(0.01, remaining)
    model.optimize()
    if not model.SolCount:
      termination = f"LP stopped with status {model.Status}"
      break
    floating = np.asarray(q.X)
    energies = np.asarray(features @ floating).reshape(-1)
    inferred = []
    minima = []
    for row, valid in enumerate(labels):
      ranked = sorted(valid, key=lambda word: (
        float(energies[(packed[row] << state_count) | word]), word,
      ))
      inferred.append(ranked[0])
      minima.append(float(energies[(packed[row] << state_count) | ranked[0]]))
    zero_fibers = sum(value <= 1e-7 for value in minima)
    score = (-zero_fibers, max(minima),
             sum(max(0.0, value) for value in minima))
    if best is None or score < best[0]:
      best = (
        score, tuple(inferred), tuple(map(float, floating)),
        tuple(row for row, value in enumerate(minima) if value <= 1e-7),
      )
    changed = sum(a != b for a, b in zip(selected, inferred))
    history.append({
      "iteration": iteration,
      "maximum_minimum_energy": score[1],
      "sum_positive_minimum_energy": score[2],
      "zero_fibers": zero_fibers,
      "locked_fibers": len(locked),
      "changed_labels": changed,
      "objective": float(model.ObjVal),
    })
    if zero_fibers == len(labels):
      status, coefficients, _core = _oracle(
        bits, features, margins, packed, tuple(inferred), state_count,
        deadline - time.monotonic(),
      )
      if status == "sat":
        integer_energies = np.asarray(
          features @ np.asarray(coefficients)
        ).reshape(-1)
        if np.any(integer_energies < margins) or any(
            integer_energies[(packed[row] << state_count) | inferred[row]] != 0
            for row in range(len(labels))):
          raise AssertionError("alternating certificate failed exact audit")
        result = {
          "selected_words": inferred,
          "coefficients": list(coefficients),
          "maximum_absolute_coefficient": max(map(abs, coefficients)),
          "nnz": sum(value != 0 for value in coefficients),
          "total_radix_variables": 18 + state_count,
        }
        termination = "verified alternating decoder chart"
        break
    key = tuple(inferred)
    repeated = key in seen
    seen[key] = iteration
    selected = inferred
    if lock_zero_fibers:
      new_locked = []
      for row, word in enumerate(inferred):
        if row in locked:
          selected[row] = locked[row]
          continue
        index = (packed[row] << state_count) | word
        if float(energies[index]) <= 1e-7:
          locked[row] = word
          new_locked.append((row, word))
      for row, word in new_locked:
        index = (packed[row] << state_count) | word
        raw = np.asarray(features[index].toarray()).reshape(-1)
        locked_constraints.append(model.addConstr(
          gp.quicksum(int(value) * q[position]
                      for position, value in enumerate(raw) if value) == 0,
          name=f"locked_{row}_{word}",
        ))
    if reweighted_slacks:
      slack_values = np.asarray(slack.X)
      jitter = np.asarray([generator.uniform(0.75, 1.25) for _row in labels])
      slack_weights = jitter / (0.05 + slack_values)
      slack_weights /= float(np.mean(slack_weights))
      set_objective()
    if repeated or changed == 0:
      ranked_rows = sorted(range(len(labels)), key=lambda row: (
        minima[row], len(labels[row]), generator.random(),
      ), reverse=True)
      changed_rows = 0
      for row in ranked_rows[:max(perturb_groups, top_k)]:
        if row in locked:
          continue
        alternatives = [word for word in labels[row] if word != selected[row]]
        if not alternatives:
          continue
        selected[row] = generator.choice(alternatives)
        changed_rows += 1
        if changed_rows >= perturb_groups:
          break
  model.dispose()
  cardinalities = tuple(map(len, labels))
  return {
    "format": "cryptoqubo.dyadic-fixed-decoder-alternating.v1",
    "status": "sat" if result else "unknown",
    "verified": result is not None,
    "offset": int(decoder["offset"]),
    "input_weights": list(map(int, decoder["input_weights"])),
    "state_weights": list(map(int, decoder["state_weights"])),
    "total_radix_variables": 18 + state_count,
    "ambiguous_semantics": sum(value > 1 for value in cardinalities),
    "iterations": len(history),
    "distinct_charts": len(seen),
    "reweighted_slacks": reweighted_slacks,
    "lock_zero_fibers": lock_zero_fibers,
    "locked_fibers": len(locked),
    "best_zero_fibers": None if best is None else -best[0][0],
    "best_maximum_minimum_energy": None if best is None else best[0][1],
    "best_sum_positive_minimum_energy": None if best is None else best[0][2],
    "best_selected_words": None if best is None else list(best[1]),
    "best_floating_coefficients": None if best is None else list(best[2]),
    "best_zero_rows": None if best is None else list(best[3]),
    "locked_words": {str(row): word for row, word in sorted(locked.items())},
    "history": history,
    "result": result,
    "termination": termination,
    "elapsed_seconds": time.monotonic() - started,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("decoder", type=Path)
  parser.add_argument("--timeout", type=float, default=180)
  parser.add_argument("--iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--perturb-groups", type=int, default=8)
  parser.add_argument("--top-k", type=int, default=16)
  parser.add_argument("--reweighted-slacks", action="store_true")
  parser.add_argument("--lock-zero-fibers", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    json.loads(args.decoder.read_text(encoding="utf-8")),
    args.timeout, args.iterations, args.threads, args.seed,
    args.perturb_groups, args.top_k, args.reweighted_slacks,
    args.lock_zero_fibers,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "total_radix_variables", "iterations",
    "distinct_charts", "best_zero_fibers", "locked_fibers",
    "best_maximum_minimum_energy",
    "best_sum_positive_minimum_energy", "termination", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
