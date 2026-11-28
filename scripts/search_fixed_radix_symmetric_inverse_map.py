#!/usr/bin/env python3
"""Technology-map modular inversion over one fixed covering radix.

Unlike the fully joint affine search, raw words that decode to zero/nonunits
are ordinary don't-cares.  This matches the modular leaf interface: every
unit must have at least one raw representative, while unused codewords are
excluded by a separate domain gadget.  The model fits the inverse value as a
modular affine combination of raw bit copies and bounded symmetric cells.
"""

from __future__ import annotations

import argparse
import json
from math import gcd
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_affine_modinv_symmetric_basis import technology_dictionary


def _residues(modulus: int, basis: tuple[int, ...], offset: int) -> tuple[int, ...]:
  return tuple(
    (offset + sum(
      basis[bit] for bit in range(len(basis)) if word & (1 << bit)
    )) % modulus
    for word in range(1 << len(basis))
  )


def verify(result: dict, columns: list[bytes]) -> bool:
  if result.get("status") != "sat":
    return False
  modulus = int(result["modulus"])
  basis = tuple(map(int, result["right_basis"]))
  residues = _residues(modulus, basis, int(result["right_offset"]))
  seen = set()
  for word, residue in enumerate(residues):
    if gcd(residue, modulus) != 1:
      continue
    left = int(result["left_offset"])
    left += sum(
      ((word >> bit) & 1) * int(result["left_copy_weights"][bit])
      for bit in range(len(basis))
    )
    left += sum(
      columns[int(item["index"])][word] * int(item["weight"])
      for item in result["chosen"]
    )
    if left * residue % modulus != 1:
      return False
    seen.add(residue)
  return seen == {value for value in range(modulus) if gcd(value, modulus) == 1}


def solve(
    modulus: int,
    right_basis: tuple[int, ...],
    right_offset: int,
    technology: str,
    maximum_arity: int,
    maximum_physical_left: int,
    timeout: float,
    threads: int,
    seed: int,
    polish: bool = False,
) -> dict:
  import gurobipy as gp

  width = len(right_basis)
  residues = _residues(modulus, right_basis, right_offset)
  units = {value for value in range(modulus) if gcd(value, modulus) == 1}
  represented = {value for value in residues if value in units}
  if represented != units:
    missing = sorted(units - represented)
    raise ValueError(f"right radix misses unit residues {missing}")
  valid_rows = tuple(
    word for word, residue in enumerate(residues) if residue in units
  )
  columns, metadata, costs = technology_dictionary(
    width, technology, maximum_arity,
  )
  model = gp.Model(f"fixed_radix_modinv_{modulus}_{technology}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1

  offset = model.addVar(
    lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER, name="offset"
  )
  raw_weight = model.addVars(
    width, lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER, name="raw"
  )
  raw_used = model.addVars(width, vtype=gp.GRB.BINARY, name="raw_used")
  gate_weight = model.addVars(
    len(columns), lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="gate_weight",
  )
  gate_used = model.addVars(
    len(columns), vtype=gp.GRB.BINARY, name="gate_used"
  )
  quotient = model.addVars(
    valid_rows, lb=-(width + maximum_physical_left + 1),
    ub=width + maximum_physical_left + 1,
    vtype=gp.GRB.INTEGER, name="quotient",
  )
  for bit in range(width):
    model.addConstr(raw_weight[bit] <= (modulus - 1) * raw_used[bit])
    model.addConstr(raw_weight[bit] >= raw_used[bit])
  for index in range(len(columns)):
    model.addConstr(gate_weight[index] <= (modulus - 1) * gate_used[index])
    model.addConstr(gate_weight[index] >= gate_used[index])
  physical_left = raw_used.sum() + gp.quicksum(
    costs[index] * gate_used[index] for index in range(len(columns))
  )
  model.addConstr(physical_left <= maximum_physical_left)
  for word in valid_rows:
    target = pow(residues[word], -1, modulus)
    model.addConstr(
      offset
      + gp.quicksum(
        ((word >> bit) & 1) * raw_weight[bit] for bit in range(width)
      )
      + gp.quicksum(
        columns[index][word] * gate_weight[index]
        for index in range(len(columns)) if columns[index][word]
      )
      - target == modulus * quotient[word]
    )
  # Feasibility is the expensive question.  Variable minimization is a
  # deliberately separate polish pass so a usable incumbent is not delayed
  # by proving that every smaller technology budget is impossible.
  model.setObjective(physical_left if polish else 0.0, gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount else "unknown"
  )
  result = {
    "format": "cryptoqubo.fixed-radix-symmetric-inverse-map.v1",
    "scope": (
      "exact inverse coordinate map on every unit-decoding raw word; "
      "domain exclusion and assembled-QUBO routing remain separate"
    ),
    "modulus": modulus,
    "technology": technology,
    "maximum_arity": maximum_arity,
    "dictionary_size": len(columns),
    "right_basis": list(right_basis),
    "right_offset": right_offset % modulus,
    "valid_raw_words": len(valid_rows),
    "invalid_raw_words": (1 << width) - len(valid_rows),
    "maximum_physical_left": maximum_physical_left,
    "polish": polish,
    "status": status,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
  }
  if model.SolCount:
    chosen = []
    for index, item in enumerate(metadata):
      weight = int(round(gate_weight[index].X))
      if weight:
        chosen.append({**item, "index": index, "weight": weight})
    left_physical = int(round(physical_left.getValue()))
    result.update({
      "left_offset": int(round(offset.X)) % modulus,
      "left_copy_weights": [
        int(round(raw_weight[bit].X)) % modulus for bit in range(width)
      ],
      "chosen": chosen,
      "left_physical_coordinates": left_physical,
      "total_leaf_variables_before_domain_and_routing": width + left_physical,
    })
  result["verified"] = verify(result, columns)
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--right-basis", required=True)
  parser.add_argument("--right-offset", type=int, default=0)
  parser.add_argument(
    "--technology",
    choices=("semantic", "q2", "q2_basic", "q3", "q4", "q4_upper"),
    default="q2",
  )
  parser.add_argument("--maximum-arity", type=int, default=4)
  parser.add_argument("--maximum-physical-left", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--polish", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  basis = tuple(int(value) for value in args.right_basis.split(","))
  result = solve(
    args.modulus, basis, args.right_offset, args.technology,
    args.maximum_arity, args.maximum_physical_left,
    args.timeout, args.threads, args.seed, args.polish,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result.get(key) for key in (
    "modulus", "technology", "dictionary_size", "status", "verified",
    "left_physical_coordinates",
    "total_leaf_variables_before_domain_and_routing", "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
