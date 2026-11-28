#!/usr/bin/env python3
"""Probe a p=23 leaf whose code legality is enforced once outside the leaf."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.probe_p23_digit_coordinate_qubos import MODULUS, decoder
from scripts.scan_modular_basis_pair_catalog import qubo_features


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("encoding")
  parser.add_argument("--timeout", type=float, default=60.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--separation-batch", type=int, default=4096)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  decoded, metadata = decoder(args.encoding)
  if metadata["kind"] != "constrained":
    raise ValueError("this probe expects a constrained decoder")
  if np.count_nonzero(decoded >= 0) != MODULUS:
    raise ValueError("this first probe expects one codeword per residue")
  width = int(metadata["width"])
  total_variables = 2 * width
  row_count = 1 << total_variables
  words = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(total_variables, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  mask = (1 << width) - 1
  left = decoded[(words & mask).astype(np.int64)]
  right = decoded[(words >> width).astype(np.int64)]
  legal = (left >= 0) & (right >= 0)
  valid = legal & (
    left.astype(np.int64) * right.astype(np.int64) % MODULUS == 1
  )
  zero_rows = np.flatnonzero(valid)
  positive_rows = np.flatnonzero(legal & ~valid)

  import gurobipy as gp
  from gurobipy import GRB
  model = gp.Model("p23_shared_automaton_leaf")
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = args.threads
  model.Params.TimeLimit = args.timeout
  model.Params.Seed = args.seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  q = model.addMVar(
    features.shape[1], lb=-2, ub=2, vtype=GRB.INTEGER, name="q"
  )
  model.addMConstr(
    features[zero_rows], q, GRB.EQUAL,
    np.zeros(len(zero_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[positive_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(positive_rows), dtype=np.float64),
  )
  model.setObjective(0.0, GRB.MINIMIZE)
  active_nonnegative = set(map(int, np.concatenate((zero_rows, positive_rows))))
  started = time.monotonic()
  rounds = 0
  coefficients = None
  status = "unknown"
  try:
    while True:
      remaining = args.timeout - (time.monotonic() - started)
      if remaining <= 0:
        status = "timeout"
        break
      model.Params.TimeLimit = remaining
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        status = "bounded_unsat"
        break
      if not model.SolCount:
        status = "timeout"
        break
      candidate = np.rint(q.X).astype(np.int64)
      energies = features @ candidate
      negative = np.flatnonzero(energies < 0)
      new_rows = [int(row) for row in negative if int(row) not in active_nonnegative]
      if not new_rows:
        if np.any(energies[zero_rows] != 0):
          raise AssertionError("zero equality failed")
        if np.any(energies[positive_rows] < 1):
          raise AssertionError("legal invalid gap failed")
        coefficients = tuple(map(int, candidate))
        status = "sat"
        break
      selected = sorted(new_rows, key=lambda row: energies[row])[
        :args.separation_batch
      ]
      active_nonnegative.update(selected)
      model.addMConstr(
        features[selected], q, GRB.GREATER_EQUAL,
        np.zeros(len(selected), dtype=np.float64),
      )
      rounds += 1
  finally:
    model.dispose()
  payload = {
    "format": "cryptoqubo.p23-shared-automaton-leaf.v1",
    "modulus": MODULUS, "target": 1, "encoding": args.encoding,
    **metadata, "variables_per_operand": width,
    "total_variables": total_variables,
    "legal_words_per_operand": int(np.count_nonzero(decoded >= 0)),
    "zero_rows": len(zero_rows), "positive_legal_rows": len(positive_rows),
    "status": status, "rounds": rounds,
    "elapsed_seconds": time.monotonic() - started,
    "coefficients": list(coefficients or ()),
    "max_abs_coefficient": max(map(abs, coefficients), default=None)
    if coefficients is not None else None,
    "nonzero_coefficients": sum(value != 0 for value in coefficients)
    if coefficients is not None else None,
    "coefficient_l1": sum(map(abs, coefficients))
    if coefficients is not None else None,
    "composition_contract": (
      "leaf is globally nonnegative; shared automaton must be zero exactly "
      "on legal operand codewords and positive on illegal codewords"
    ),
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "encoding", "total_variables", "status", "rounds",
    "max_abs_coefficient", "nonzero_coefficients", "elapsed_seconds",
  )}, indent=2))


if __name__ == "__main__":
  main()
