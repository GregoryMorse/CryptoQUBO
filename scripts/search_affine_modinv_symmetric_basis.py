#!/usr/bin/env python3
"""Jointly search affine modular-inverse radices and circuit state columns.

Every raw input word is assigned a nonzero residue and the affine input code
must cover every unit.  The output radix is an affine combination of copies
of input bits and selected symmetric circuit columns, and is constrained to
decode to the inverse on every raw word.  Consequently a SAT result is a
complete functional transversal: representative/minterm selection is gone.

Technology modes deliberately distinguish semantic exploration from honest
QUBO costs.  ``q2`` and ``q4`` use the complete bounded symmetric-gate
technology catalog (with solver-free universal fallbacks), so arbitrary
popcount accept sets are available rather than only AND/OR/majority.  A cell
cost is its output coordinate plus its private witness coordinates.  The
legacy duplicated-output basis remains available as ``q2_basic`` for direct
comparisons.  Global coefficient accumulation and fanout routing must still
be audited before promotion to an assembled QUBO certificate.
"""

from __future__ import annotations

import argparse
import json
from math import ceil, log2
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.search_dyadic_symmetric_gate_basis import (
  symmetric_gate_dictionary,
)
from compiler.symmetric_gate_technology import best_symmetric_gate_cell


def technology_dictionary(
    width: int,
    technology: str,
    maximum_arity: int,
) -> tuple[list[bytes], list[dict], list[int]]:
  columns, metadata = symmetric_gate_dictionary(
    width + 1, 2, maximum_arity, True,
  )
  retained_columns: list[bytes] = []
  retained_metadata: list[dict] = []
  costs: list[int] = []
  for column, item in zip(columns, metadata):
    arity = int(item["arity"])
    accepted = tuple(item["accepted_weights"])
    if technology == "semantic":
      cost = 1
    elif technology == "q2_basic":
      is_and_or = (
        arity == 2
        and accepted in ((0,), (2,), (0, 1), (1, 2))
      )
      is_majority = (
        arity == 3 and accepted in ((0, 1), (2, 3))
      )
      if not (is_and_or or is_majority):
        continue
      cost = 2
    elif technology in ("q2", "q4"):
      cap = int(technology[1:])
      cell = best_symmetric_gate_cell(arity, accepted, cap)
      if cell is None:
        continue
      cost = cell.physical_output_cost
      item = {
        **item,
        "technology_cap": cap,
        "technology_auxiliaries": cell.auxiliary_count,
        "technology_maximum_absolute_coefficient": (
          cell.maximum_absolute_coefficient
        ),
        "technology_nnz": cell.nonzero_coefficients,
        "technology_l1": cell.l1_norm,
        "technology_source": cell.source,
        "technology_input_complements": list(cell.input_complements),
        "technology_output_complement": cell.output_complement,
        "minimum_auxiliary_proven_within_symmetric_model": (
          cell.minimum_auxiliary_proven_within_symmetric_model
        ),
      }
    elif technology == "q3":
      is_and_or = (
        arity == 2
        and accepted in ((0,), (2,), (0, 1), (1, 2))
      )
      is_majority = (
        arity == 3 and accepted in ((0, 1), (2, 3))
      )
      if not (is_and_or or is_majority):
        continue
      cost = 1
    elif technology == "q4_upper":
      # Universal thermometer output-gate upper bound: one output coordinate
      # plus `arity` internal thermometer variables.  This is not minimal.
      cost = 1 + arity
    else:
      raise ValueError(f"unknown technology {technology!r}")
    retained_columns.append(column)
    retained_metadata.append({**item, "technology_cost": cost})
    costs.append(cost)
  return retained_columns, retained_metadata, costs


def _split_duplicate_weight(weight: int, modulus: int) -> tuple[int, int]:
  """Split a nonzero residue into two nonzero duplicated-output weights."""
  first = 1
  second = (weight - first) % modulus
  if second == 0:
    first = 2
    second = (weight - first) % modulus
  if not first or not second or (first + second) % modulus != weight:
    raise AssertionError("failed to split duplicated state weight")
  return first, second


def verify(result: dict, columns: list[bytes]) -> bool:
  if result.get("status") != "sat":
    return False
  modulus = int(result["modulus"])
  width = int(result["input_width"])
  seen = set()
  for word in range(1 << width):
    right = int(result["right_offset"])
    right += sum(
      ((word >> bit) & 1) * int(result["right_basis"][bit])
      for bit in range(width)
    )
    right %= modulus
    left = int(result["left_offset"])
    left += sum(
      ((word >> bit) & 1) * int(result["left_copy_weights"][bit])
      for bit in range(width)
    )
    left += sum(
      columns[int(item["index"])][word] * int(item["weight"])
      for item in result["chosen"]
    )
    left %= modulus
    if right == 0 or left * right % modulus != 1:
      return False
    seen.add(right)
  return seen == set(range(1, modulus))


def solve(
    modulus: int,
    width: int,
    technology: str,
    maximum_arity: int,
    maximum_physical_left: int,
    timeout: float,
    threads: int,
    seed: int,
    polish: bool = False,
) -> dict:
  import gurobipy as gp

  if modulus < 3:
    raise ValueError("modulus must be at least three")
  if width < ceil(log2(modulus - 1)):
    raise ValueError("input width cannot cover every unit")
  columns, metadata, costs = technology_dictionary(
    width, technology, maximum_arity,
  )
  rows = 1 << width
  units = tuple(range(1, modulus))
  inverses = {unit: pow(unit, -1, modulus) for unit in units}

  model = gp.Model(f"affine_modinv_{modulus}_{technology}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1

  right_offset = model.addVar(
    lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER, name="right_offset"
  )
  left_offset = model.addVar(
    lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER, name="left_offset"
  )
  right_weight = model.addVars(
    width, lb=1, ub=modulus - 1, vtype=gp.GRB.INTEGER,
    name="right_weight",
  )
  left_weight = model.addVars(
    width, lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER,
    name="left_weight",
  )
  left_used = model.addVars(width, vtype=gp.GRB.BINARY, name="left_used")
  gate_weight = model.addVars(
    len(columns), lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER,
    name="gate_weight",
  )
  gate_used = model.addVars(
    len(columns), vtype=gp.GRB.BINARY, name="gate_used"
  )
  assignment = model.addVars(rows, units, vtype=gp.GRB.BINARY, name="unit")
  right_quotient = model.addVars(
    rows, lb=-(width + 1), ub=width + 1,
    vtype=gp.GRB.INTEGER, name="right_q",
  )
  left_quotient = model.addVars(
    rows, lb=-(width + maximum_physical_left + 1),
    ub=width + maximum_physical_left + 1,
    vtype=gp.GRB.INTEGER, name="left_q",
  )

  for bit in range(width):
    model.addConstr(left_weight[bit] <= (modulus - 1) * left_used[bit])
    model.addConstr(left_weight[bit] >= left_used[bit])
  for index in range(len(columns)):
    model.addConstr(gate_weight[index] <= (modulus - 1) * gate_used[index])
    model.addConstr(gate_weight[index] >= gate_used[index])
  physical_left = (
    left_used.sum()
    + gp.quicksum(costs[index] * gate_used[index]
                  for index in range(len(columns)))
  )
  model.addConstr(physical_left <= maximum_physical_left)

  for word in range(rows):
    model.addConstr(gp.quicksum(assignment[word, unit] for unit in units) == 1)
    model.addConstr(
      right_offset
      + gp.quicksum(
        ((word >> bit) & 1) * right_weight[bit] for bit in range(width)
      )
      - modulus * right_quotient[word]
      == gp.quicksum(unit * assignment[word, unit] for unit in units)
    )
    model.addConstr(
      left_offset
      + gp.quicksum(
        ((word >> bit) & 1) * left_weight[bit] for bit in range(width)
      )
      + gp.quicksum(
        columns[index][word] * gate_weight[index]
        for index in range(len(columns)) if columns[index][word]
      )
      - modulus * left_quotient[word]
      == gp.quicksum(
        inverses[unit] * assignment[word, unit] for unit in units
      )
    )
  for unit in units:
    model.addConstr(gp.quicksum(assignment[word, unit] for word in range(rows)) >= 1)

  # Find a feasible construction first.  Minimum-width proof/polish is a
  # separate run because it can hide an incumbent for the entire time limit.
  model.setObjective(physical_left if polish else 0.0, gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount
    else "unknown"
  )
  chosen = []
  left_copy_weights: list[int] = []
  right_basis: list[int] = []
  offsets = (None, None)
  physical = None
  if model.SolCount:
    offsets = (int(round(left_offset.X)), int(round(right_offset.X)))
    left_copy_weights = [int(round(left_weight[bit].X)) for bit in range(width)]
    right_basis = [int(round(right_weight[bit].X)) for bit in range(width)]
    for index, item in enumerate(metadata):
      weight = int(round(gate_weight[index].X))
      if not weight:
        continue
      record = {**item, "index": index, "weight": weight}
      if technology == "q2_basic":
        record["duplicated_radix_weights"] = list(
          _split_duplicate_weight(weight, modulus)
        )
      chosen.append(record)
    physical = int(round(physical_left.getValue()))

  result = {
    "format": "cryptoqubo.affine-modinv-symmetric-basis.v1",
    "scope": (
      "joint affine radix and functional circuit-column synthesis; global "
      "QUBO routing/accumulation audit remains required"
    ),
    "modulus": modulus,
    "input_width": width,
    "technology": technology,
    "maximum_arity": maximum_arity,
    "dictionary_size": len(columns),
    "maximum_physical_left": maximum_physical_left,
    "polish": polish,
    "status": status,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "left_physical_coordinates": physical,
    "total_leaf_variables_before_routing": (
      width + physical if physical is not None else None
    ),
    "left_offset": offsets[0],
    "left_copy_weights": left_copy_weights,
    "right_offset": offsets[1],
    "right_basis": right_basis,
    "chosen": chosen,
  }
  result["verified"] = verify(result, columns)
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int)
  parser.add_argument(
    "--technology",
    choices=("semantic", "q2", "q2_basic", "q3", "q4", "q4_upper"),
    default="q2",
  )
  parser.add_argument("--maximum-arity", type=int, default=3)
  parser.add_argument("--maximum-physical-left", type=int, required=True)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--polish", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  width = args.width or ceil(log2(args.modulus))
  result = solve(
    args.modulus, width, args.technology, args.maximum_arity,
    args.maximum_physical_left, args.timeout, args.threads, args.seed,
    args.polish,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "modulus", "technology", "dictionary_size", "status", "verified",
    "left_physical_coordinates", "total_leaf_variables_before_routing",
    "seconds", "nodes",
  )}))


if __name__ == "__main__":
  main()
