#!/usr/bin/env python3
"""Search a dyadic inverse radix over direct symmetric gate coordinates.

This is deliberately a *semantic feasibility* stage.  It asks whether the
inverse table modulo ``2**r`` lies in the modular affine span of the raw input
bits and a small number of symmetric Boolean functions on selected subsets.
It does not claim that each selected function is a one-variable QUBO gadget:
the chosen columns must subsequently be technology-mapped, with shared
thermometers and all internal variables counted.

For exponent ``r`` the right word has ``r-1`` bits and represents the odd
unit ``1 + 2*y``.  A solution with at most four/five state columns is the
necessary semantic condition for a 22/23-variable modulus-1024 chart before
gate-compilation overhead.
"""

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


def symmetric_gate_dictionary(
    exponent: int,
    minimum_arity: int = 2,
    maximum_arity: int = 3,
    include_literal_phases: bool = True,
) -> tuple[list[bytes], list[dict]]:
  """Return distinct full-cube columns for all requested symmetric gates."""

  width = exponent - 1
  if not 1 <= minimum_arity <= maximum_arity <= width:
    raise ValueError("require 1 <= minimum_arity <= maximum_arity < exponent")
  row_count = 1 << width
  columns: list[bytes] = []
  metadata: list[dict] = []
  seen: set[bytes] = set()
  constants = {bytes(row_count), bytes([1]) * row_count}
  raw_columns = {
    bytes((word >> bit) & 1 for word in range(row_count))
    for bit in range(width)
  }
  for arity in range(minimum_arity, maximum_arity + 1):
    for inputs in itertools.combinations(range(width), arity):
      phases = range(1 << arity) if include_literal_phases else (0,)
      for phase_mask in phases:
        # A mask specifies f(0),...,f(arity) after free complementation of
        # any selected input literals.  Literal phases are essential: the
        # verified modulus-1024 majority chart uses a complemented binary
        # port gauge.
        for accept_mask in range(1, (1 << (arity + 1)) - 1):
          values = bytes(
            (
              accept_mask
              >> sum(
                ((word >> bit) & 1) ^ ((phase_mask >> local) & 1)
                for local, bit in enumerate(inputs)
              )
            ) & 1
            for word in range(row_count)
          )
          if values in constants or values in raw_columns or values in seen:
            continue
          seen.add(values)
          accepted = [
            weight for weight in range(arity + 1)
            if (accept_mask >> weight) & 1
          ]
          complemented = [
            inputs[local] for local in range(arity)
            if (phase_mask >> local) & 1
          ]
          columns.append(values)
          metadata.append({
            "arity": arity,
            "inputs": list(inputs),
            "phase_mask": phase_mask,
            "complemented_inputs": complemented,
            "accept_mask": accept_mask,
            "accepted_weights": accepted,
            "name": f"sym{arity}_{accept_mask:0{arity + 1}b}"
                    f"_p{phase_mask:0{arity}b}"
                    f"({','.join(f'y{i}' for i in inputs)})",
          })
  return columns, metadata


def verify_identity(result: dict, columns: list[bytes]) -> bool:
  if result.get("status") != "sat":
    return False
  exponent = int(result["exponent"])
  modulus = 1 << exponent
  width = exponent - 1
  chosen = result["chosen"]
  raw_weights = result["raw_weights"]
  offset = int(result["left_offset"])
  for word in range(1 << width):
    value = offset + sum(
      ((word >> bit) & 1) * raw_weights[bit]
      for bit in range(width)
    )
    value += sum(
      columns[item["index"]][word] * item["weight"]
      for item in chosen
    )
    if value % modulus != pow(1 + 2 * word, -1, modulus):
      return False
  return True


def solve(
    exponent: int,
    maximum_states: int,
    minimum_arity: int,
    maximum_arity: int,
    timeout: float,
    threads: int,
    seed: int,
    include_literal_phases: bool = True,
) -> dict:
  import gurobipy as gp

  modulus = 1 << exponent
  width = exponent - 1
  row_count = 1 << width
  columns, metadata = symmetric_gate_dictionary(
    exponent, minimum_arity, maximum_arity, include_literal_phases,
  )
  targets = tuple(
    pow(1 + 2 * word, -1, modulus) for word in range(row_count)
  )
  model = gp.Model(
    f"dyadic_symmetric_basis_r{exponent}_s{maximum_states}"
  )
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1

  offset = model.addVar(lb=0, ub=modulus - 1,
                        vtype=gp.GRB.INTEGER, name="offset")
  raw = model.addVars(width, lb=0, ub=modulus - 1,
                      vtype=gp.GRB.INTEGER, name="raw")
  weights = model.addVars(len(columns), lb=0, ub=modulus - 1,
                          vtype=gp.GRB.INTEGER, name="weight")
  selected = model.addVars(len(columns), vtype=gp.GRB.BINARY,
                           name="selected")
  quotient = model.addVars(
    row_count,
    lb=-(width + maximum_states + 1),
    ub=width + maximum_states + 1,
    vtype=gp.GRB.INTEGER,
    name="quotient",
  )
  for index in range(len(columns)):
    model.addConstr(weights[index] <= (modulus - 1) * selected[index])
    model.addConstr(weights[index] >= selected[index])
  model.addConstr(selected.sum() <= maximum_states)
  for word in range(row_count):
    model.addConstr(
      offset
      + gp.quicksum(
        ((word >> bit) & 1) * raw[bit] for bit in range(width)
      )
      + gp.quicksum(
        columns[index][word] * weights[index]
        for index in range(len(columns)) if columns[index][word]
      )
      - modulus * quotient[word]
      == targets[word]
    )
  warm_start = None
  if exponent == 10 and maximum_states >= 6:
    # Transport the exhaustively verified 24-variable chart from its
    # complemented-low-bit port gauge into the standard odd-unit word.
    # This is a positive control for the semantic model, not a bound on the
    # four/five-state frontier.
    triples = (
      (0, 2, 3), (0, 1, 3), (0, 1, 5),
      (0, 1, 4), (0, 1, 2), (0, 2, 4),
    )
    state_weights = (256, 384, 512, 768, 64, 512)
    accepted_sets = (
      (2, 3), (2, 3), (2, 3), (2, 3), (0, 1), (2, 3),
    )
    lookup = {
      (
        tuple(item["inputs"]), tuple(item["complemented_inputs"]),
        tuple(item["accepted_weights"]),
      ): index
      for index, item in enumerate(metadata)
    }
    chosen_indices = [
      lookup[(triple, (), accepted)]
      for triple, accepted in zip(triples, accepted_sets)
    ]
    offset.Start = 961
    known_raw = (682, 204, 568, 240, 992, 960, 896, 768, 512)
    for bit, value in enumerate(known_raw):
      raw[bit].Start = value
    chosen_weight = dict(zip(chosen_indices, state_weights))
    for index in range(len(columns)):
      value = chosen_weight.get(index, 0)
      selected[index].Start = int(bool(value))
      weights[index].Start = value
    for word in range(row_count):
      total = 961 + sum(
        ((word >> bit) & 1) * known_raw[bit] for bit in range(width)
      )
      total += sum(
        columns[index][word] * value
        for index, value in chosen_weight.items()
      )
      quotient[word].Start = (total - targets[word]) // modulus
    warm_start = {
      "source": "verified modulus-1024 six-majority chart",
      "selected_indices": chosen_indices,
    }
  model.setObjective(selected.sum(), gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount
    else "unknown"
  )
  chosen: list[dict] = []
  raw_weights: list[int] = []
  left_offset = None
  if model.SolCount:
    left_offset = int(round(offset.X))
    raw_weights = [int(round(raw[index].X)) for index in range(width)]
    for index, item in enumerate(metadata):
      weight = int(round(weights[index].X))
      if weight:
        chosen.append({**item, "index": index, "weight": weight})
  result = {
    "format": "cryptoqubo.dyadic-symmetric-semantic-basis.v1",
    "scope": (
      "semantic radix feasibility only; gate-internal variables and "
      "coefficient accumulation are not yet compiled"
    ),
    "exponent": exponent,
    "modulus": modulus,
    "right_width": width,
    "minimum_arity": minimum_arity,
    "maximum_arity": maximum_arity,
    "include_literal_phases": include_literal_phases,
    "dictionary_size": len(columns),
    "maximum_states": maximum_states,
    "status": status,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "selected_states": len(chosen) if model.SolCount else None,
    "semantic_radix_variables": (
      2 * width + len(chosen) if model.SolCount else None
    ),
    "left_offset": left_offset,
    "raw_weights": raw_weights,
    "right_offset": 1,
    "right_basis": [1 << (bit + 1) for bit in range(width)],
    "chosen": chosen,
    "warm_start": warm_start,
  }
  result["verified"] = verify_identity(result, columns)
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--maximum-states", type=int, required=True)
  parser.add_argument("--minimum-arity", type=int, default=2)
  parser.add_argument("--maximum-arity", type=int, default=3)
  parser.add_argument(
    "--no-literal-phases", action="store_true",
    help="omit free input complementation (mainly a negative control)",
  )
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = solve(
    args.exponent, args.maximum_states,
    args.minimum_arity, args.maximum_arity,
    args.timeout, args.threads, args.seed, not args.no_literal_phases,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "exponent", "dictionary_size", "maximum_states", "status",
    "verified", "selected_states", "semantic_radix_variables", "seconds",
    "nodes",
  )}))


if __name__ == "__main__":
  main()
