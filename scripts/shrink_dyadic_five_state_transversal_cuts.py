#!/usr/bin/env python3
"""Shrink r=10 transversal Benders cuts by exact-row deletion tests."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _setup,
)


def _selected_indices(rows, choices, labels, packed):
  return [(packed[row] << 5) | labels[row][selected]
          for row, selected in zip(rows, choices)]


def _scipy_infeasible(features, margins, labels, packed, rows, choices):
  equality = features[_selected_indices(rows, choices, labels, packed)]
  solved = linprog(
    np.zeros(features.shape[1]), A_ub=-features, b_ub=-margins,
    A_eq=equality, b_eq=np.zeros(len(rows)),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  return solved.status == 2


def _greedy_shrink(features, margins, labels, packed, rows, choices):
  rows = list(rows)
  choices = list(choices)
  calls = 0
  changed = True
  while changed:
    changed = False
    for index in range(len(rows) - 1, -1, -1):
      trial_rows = rows[:index] + rows[index + 1:]
      trial_choices = choices[:index] + choices[index + 1:]
      calls += 1
      if _scipy_infeasible(
        features, margins, labels, packed, trial_rows, trial_choices,
      ):
        rows, choices = trial_rows, trial_choices
        changed = True
  return tuple(rows), tuple(choices), calls


def _gurobi_infeasible(model, q, features, labels, packed, rows, choices):
  import gurobipy as gp
  from gurobipy import GRB
  equality = features[_selected_indices(rows, choices, labels, packed)]
  selected = model.addMConstr(
    equality, q, GRB.EQUAL, np.zeros(len(rows)), name="shrunk_core",
  )
  model.optimize()
  status = model.Status
  model.remove(selected)
  model.update()
  return status == GRB.INFEASIBLE


def shrink(args):
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  source_payload = json.loads(args.input.read_text(encoding="utf-8"))
  if source_payload.get("format") not in (
    "cryptoqubo.dyadic-five-state-transversal-benders.v1",
    "cryptoqubo.dyadic-five-state-sat-probe.v1",
  ):
    raise ValueError("input is not a five-state transversal cut record")
  (_source, offset, weights, _bits, features, margins,
   labels, _inherited, packed) = _setup()
  verifier = gp.Model("five-state-cut-shrink-verifier")
  verifier.Params.OutputFlag = 0
  verifier.Params.Threads = 1
  verifier.Params.DualReductions = 0
  q = verifier.addMVar(features.shape[1], lb=-GRB.INFINITY, name="q")
  verifier.addMConstr(features, q, GRB.GREATER_EQUAL, margins)
  verifier.setObjective(0.0)
  records = []
  scipy_calls = 0
  shrink_rejections = 0
  for ordinal, record in enumerate(source_payload.get("cuts", ())):
    if ordinal % args.shard_count != args.shard_index:
      continue
    if time.monotonic() - started >= args.timeout:
      break
    rows = tuple(map(int, record["rows"]))
    choices = tuple(map(int, record["choices"]))
    shrunk_rows, shrunk_choices, calls = _greedy_shrink(
      features, margins, labels, packed, rows, choices,
    )
    scipy_calls += calls
    if not _gurobi_infeasible(
      verifier, q, features, labels, packed, shrunk_rows, shrunk_choices,
    ):
      # Retain the original validated Farkas support rather than trusting an
      # over-aggressive floating deletion decision.
      shrunk_rows, shrunk_choices = rows, choices
      shrink_rejections += 1
      if not _gurobi_infeasible(
        verifier, q, features, labels, packed, shrunk_rows, shrunk_choices,
      ):
        raise AssertionError("source cut failed independent Gurobi validation")
    records.append({
      "source_ordinal": ordinal, "source_size": len(rows),
      "rows": list(shrunk_rows), "choices": list(shrunk_choices),
    })
  verifier.dispose()
  return {
    "format": "cryptoqubo.dyadic-five-state-transversal-benders.v1",
    "status": "cuts", "verified": True, "variables": 23,
    "decoder_offset": offset, "decoder_weights": list(weights),
    "source": str(args.input), "shard_index": args.shard_index,
    "shard_count": args.shard_count, "cuts": records,
    "cut_count": len(records), "scipy_calls": scipy_calls,
    "shrink_rejections": shrink_rejections,
    "source_size_min": min((r["source_size"] for r in records), default=None),
    "source_size_max": max((r["source_size"] for r in records), default=None),
    "shrunk_size_min": min((len(r["rows"]) for r in records), default=None),
    "shrunk_size_max": max((len(r["rows"]) for r in records), default=None),
    "shrunk_size_mean": (
      sum(len(r["rows"]) for r in records) / len(records)
      if records else None
    ),
    "elapsed_seconds": time.monotonic() - started,
    "timeout_seconds": args.timeout,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--input", type=Path, required=True)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("shard index must be in [0, shard count)")
  payload = shrink(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "verified", "shard_index", "cut_count", "shrunk_size_min",
    "shrunk_size_max", "shrunk_size_mean", "elapsed_seconds",
  )}))


if __name__ == "__main__":
  main()
