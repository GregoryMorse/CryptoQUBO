#!/usr/bin/env python3
"""Exact ANF-master/Farkas-Benders search for the r=10 transversal."""

from __future__ import annotations

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.atom_qubo import qubo_features  # noqa: E402
from scripts.search_dyadic_five_state_transversal_benders import (  # noqa: E402
  _oracle,
  _read_imported_cuts,
  _setup,
)


def _anf_masks(input_count, maximum_degree):
  masks = [0]
  for degree in range(1, maximum_degree + 1):
    masks.extend(sum(1 << index for index in term)
                 for term in combinations(range(input_count), degree))
  return tuple(masks)


def _truth_from_coefficients(coefficients, masks, rows=512):
  return tuple(
    sum(value for value, mask in zip(coefficients, masks)
        if mask == 0 or (row & mask) == mask) & 1
    for row in range(rows)
  )


def search(args):
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  (_source, offset, weights, bits, features, margins,
   labels, inherited, packed) = _setup()
  masks = _anf_masks(9, args.maximum_degree)
  master = gp.Model("five-state-anf-master")
  master.Params.OutputFlag = int(args.verbose)
  master.Params.Threads = args.threads
  master.Params.Seed = args.seed
  coefficient = master.addVars(len(masks), vtype=GRB.BINARY, name="anf")
  choice = master.addVars(512, vtype=GRB.BINARY, name="choice")
  quotient = master.addVars(
    512, lb=0, ub=max(1, len(masks) // 2),
    vtype=GRB.INTEGER, name="parity_quotient",
  )
  for row in range(512):
    active = [index for index, mask in enumerate(masks)
              if mask == 0 or (row & mask) == mask]
    master.addConstr(
      gp.quicksum(coefficient[index] for index in active)
      == choice[row] + 2 * quotient[row],
      name=f"anf_value_{row}",
    )
    choice[row].Start = inherited[row]
  inherited_anf = list(inherited)
  for bit in range(9):
    for row in range(512):
      if row & (1 << bit):
        inherited_anf[row] ^= inherited_anf[row ^ (1 << bit)]
  mask_index = {mask: index for index, mask in enumerate(masks)}
  for mask, value in enumerate(inherited_anf):
    if value and mask in mask_index:
      coefficient[mask_index[mask]].Start = 1
  imported = _read_imported_cuts(args.import_cuts)
  for number, record in enumerate(imported):
    master.addConstr(gp.quicksum(
      choice[row] if selected else 1 - choice[row]
      for row, selected in record
    ) <= len(record) - 1, name=f"imported_cut_{number}")
  # Prefer a structurally small selector without excluding larger ones.
  master.setObjective(gp.quicksum(coefficient.values()), GRB.MINIMIZE)
  cuts = []
  core_sizes = []
  candidates = 0
  oracle_seconds = 0.0
  result = None
  termination = "time/iteration bound"
  for iteration in range(1, args.maximum_iterations + 1):
    remaining = args.timeout - (time.monotonic() - started)
    if remaining <= 0:
      break
    master.Params.TimeLimit = max(0.01, remaining)
    master.optimize()
    if not master.SolCount:
      termination = (
        "ANF master infeasible" if master.Status == GRB.INFEASIBLE
        else "ANF master unknown"
      )
      break
    choices = tuple(int(round(choice[row].X)) for row in range(512))
    candidates += 1
    oracle_started = time.monotonic()
    status, q, core = _oracle(
      bits, features, margins, labels, packed, choices,
      args.timeout - (time.monotonic() - started),
    )
    oracle_seconds += time.monotonic() - oracle_started
    if status == "unknown":
      termination = "separator oracle unknown"
      break
    if status == "sat":
      anf = tuple(int(round(coefficient[index].X))
                  for index in range(len(masks)))
      if _truth_from_coefficients(anf, masks) != choices:
        raise AssertionError("ANF master truth table mismatch")
      for index, row_bits in enumerate(bits):
        energy = sum(c * f for c, f in zip(
          q, qubo_features(tuple(map(int, row_bits))),
        ))
        if energy < int(margins[index]):
          raise AssertionError("complete-cube margin failure")
      result = {
        "anf_masks": [mask for mask, value in zip(masks, anf) if value],
        "anf_terms": sum(anf), "selected_labels": [
          labels[row][selected] for row, selected in enumerate(choices)
        ],
        "coefficients": list(q),
        "maximum_absolute_coefficient": max(map(abs, q)),
        "nnz": sum(value != 0 for value in q),
      }
      termination = "verified ANF transversal found"
      break
    core_sizes.append(len(core))
    record = {"rows": list(core),
              "choices": [choices[row] for row in core]}
    cuts.append(record)
    master.addConstr(gp.quicksum(
      choice[row] if choices[row] else 1 - choice[row] for row in core
    ) <= len(core) - 1, name=f"separator_cut_{iteration}")
    master.update()
  master.dispose()
  return {
    "format": "cryptoqubo.dyadic-five-state-anf-benders.v1",
    "status": "sat" if result else (
      "unsat" if termination == "ANF master infeasible" else "unknown"
    ),
    "verified": result is not None,
    "variables": 23, "maximum_degree": args.maximum_degree,
    "anf_monomials": len(masks), "decoder_offset": offset,
    "decoder_weights": list(weights), "imported_cuts": len(imported),
    "candidates": candidates, "cuts": cuts,
    "core_size_min": min(core_sizes) if core_sizes else None,
    "core_size_max": max(core_sizes) if core_sizes else None,
    "core_size_mean": sum(core_sizes) / len(core_sizes) if core_sizes else None,
    "oracle_seconds": oracle_seconds,
    "elapsed_seconds": time.monotonic() - started,
    "termination": termination, "result": result,
  }


def main():
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--maximum-degree", type=int, choices=(1, 2, 3), default=2)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260818)
  parser.add_argument("--import-cuts", type=Path, action="append", default=[])
  parser.add_argument("--verbose", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(args)
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "maximum_degree", "anf_monomials", "candidates",
    "core_size_min", "elapsed_seconds", "termination",
  )}))


if __name__ == "__main__":
  main()
