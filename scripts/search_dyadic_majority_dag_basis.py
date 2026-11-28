#!/usr/bin/env python3
"""Search a closure-correct majority DAG for dyadic inversion.

Unlike ``search_dyadic_majority_radix_basis.py``, a nested coordinate is not
treated as an atomic truth table.  Selecting ``M(y_i,y_j,M(y_a,y_b,y_c))``
also selects (and charges for) one implementation of its inner majority.
The resulting state count is therefore an honest DAG-node count.

The model searches an affine radix identity for

  (1 + 2*y)**-1 modulo 2**r

using raw input bits and direct/nested three-input majority states.  A SAT
result is independently checked on the complete Boolean cube.  UNSAT applies
only to this explicit depth-two majority grammar.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import itertools
import json
from pathlib import Path
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))


def majority(first: int, second: int, third: int) -> int:
  return int(first + second + third >= 2)


@dataclass(frozen=True)
class MajorityFunction:
  values: tuple[int, ...]
  name: str
  direct: bool
  # A nested truth table can sometimes have several implementations.  Each
  # integer names the direct-majority state required by one implementation.
  parent_options: tuple[int, ...] = ()


def build_dictionary(
    exponent: int,
    maximum_input_index: int | None = None,
) -> tuple[MajorityFunction, ...]:
  width = exponent - 1
  active_width = (
    width if maximum_input_index is None
    else min(width, maximum_input_index + 1)
  )
  row_count = 1 << width
  direct: list[MajorityFunction] = []
  direct_by_values: dict[tuple[int, ...], int] = {}
  for first, second, third in itertools.combinations(range(active_width), 3):
    values = tuple(
      majority(
        (word >> first) & 1,
        (word >> second) & 1,
        (word >> third) & 1,
      )
      for word in range(row_count)
    )
    if values in direct_by_values:
      continue
    direct_by_values[values] = len(direct)
    direct.append(MajorityFunction(
      values, f"M(y{first},y{second},y{third})", True,
    ))

  nested_data: dict[tuple[int, ...], dict] = {}
  for parent_index, parent in enumerate(direct):
    for first, second in itertools.combinations(range(active_width), 2):
      values = tuple(
        majority(
          (word >> first) & 1,
          (word >> second) & 1,
          parent.values[word],
        )
        for word in range(row_count)
      )
      # A nested implementation equal to an existing direct coordinate does
      # not create a new state and is already represented by that coordinate.
      if values in direct_by_values:
        continue
      record = nested_data.setdefault(values, {
        "name": f"M(y{first},y{second},{parent.name})",
        "parents": set(),
      })
      record["parents"].add(parent_index)
  nested = [
    MajorityFunction(
      values,
      record["name"],
      False,
      tuple(sorted(record["parents"])),
    )
    for values, record in nested_data.items()
  ]
  return tuple((*direct, *nested))


def build_dictionary_with_incumbent(
    exponent: int,
    maximum_input_index: int | None = None,
) -> tuple[tuple[MajorityFunction, ...], dict]:
  """Add every node of the verified incumbent, including depth three."""
  from scripts.derive_dyadic_compact_state_lift import (
    optimized_exponent_eleven_base,
  )
  from scripts.derive_dyadic_quadratic_gate_lift import lift, verify

  if exponent not in (11, 12):
    raise ValueError("the audited incumbent is available at r=11 and r=12")
  current, offset, signals = optimized_exponent_eleven_base()
  if exponent == 12:
    current, offset, signals, _ = lift(current, offset, signals, 4)
  verify(current, offset, signals)

  functions = list(build_dictionary(exponent, maximum_input_index))
  by_values = {function.values: index
               for index, function in enumerate(functions)}
  row_count = 1 << (exponent - 1)
  signal_to_function = {}
  incumbent_weights = {}
  for signal_index, signal in enumerate(signals):
    if signal.kind == "input":
      continue
    values = tuple((signal.column >> row) & 1 for row in range(row_count))
    function_index = by_values.get(values)
    if function_index is None:
      state_parents = tuple(
        signal_to_function[parent]
        for parent in signal.inputs
        if signals[parent].kind != "input"
      )
      if len(state_parents) > 1:
        raise AssertionError("incumbent cell has multiple state parents")
      function_index = len(functions)
      functions.append(MajorityFunction(
        values, signal.name, not state_parents, state_parents,
      ))
      by_values[values] = function_index
    signal_to_function[signal_index] = function_index
    incumbent_weights[function_index] = (
      incumbent_weights.get(function_index, 0) + signal.weight
    ) % (1 << exponent)
  return tuple(functions), {
    "offset": offset,
    "raw_weights": tuple(
      signal.weight for signal in signals if signal.kind == "input"
    ),
    "weights": incumbent_weights,
    "indices": tuple(
      index for index, weight in incumbent_weights.items() if weight
    ),
  }


def solve(
    exponent: int,
    maximum_states: int,
    timeout: float,
    threads: int,
    seed: int,
    maximum_input_index: int | None = None,
    include_incumbent: bool = False,
) -> dict:
  import gurobipy as gp

  modulus = 1 << exponent
  width = exponent - 1
  row_count = 1 << width
  incumbent = None
  if include_incumbent:
    functions, incumbent = build_dictionary_with_incumbent(
      exponent, maximum_input_index,
    )
  else:
    functions = build_dictionary(exponent, maximum_input_index)
  direct_count = sum(function.direct for function in functions)
  targets = tuple(
    pow(1 + 2 * word, -1, modulus) for word in range(row_count)
  )

  model = gp.Model(f"dyadic_majority_dag_r{exponent}_s{maximum_states}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1
  if include_incumbent:
    # For research campaigns the first strict incumbent improvement is the
    # valuable event; stop immediately and preserve it rather than spending
    # the remaining budget proving deeper optimality.
    model.Params.BestObjStop = maximum_states - 1

  # The all-zero word fixes the offset to one exactly.
  raw = model.addVars(width, lb=0, ub=modulus - 1,
                      vtype=gp.GRB.INTEGER, name="raw")
  weights = model.addVars(len(functions), lb=0, ub=modulus - 1,
                          vtype=gp.GRB.INTEGER, name="weight")
  selected = model.addVars(len(functions), vtype=gp.GRB.BINARY,
                           name="selected")
  quotients = model.addVars(
    row_count - 1,
    lb=-(width + maximum_states),
    ub=width + maximum_states,
    vtype=gp.GRB.INTEGER,
    name="quotient",
  )
  for index in range(len(functions)):
    model.addConstr(weights[index] <= (modulus - 1) * selected[index])
    model.addConstr(weights[index] >= selected[index])

  # One implementation is chosen for every selected nested state.  Its inner
  # direct state must be present, while multiple nested nodes may share it.
  implementation_variables = {}
  for index, function in enumerate(functions):
    if function.direct:
      continue
    options = function.parent_options
    choices = []
    for parent in options:
      choice = model.addVar(vtype=gp.GRB.BINARY,
                            name=f"implementation[{index},{parent}]")
      model.addConstr(choice <= selected[parent])
      implementation_variables[index, parent] = choice
      choices.append(choice)
    model.addConstr(gp.quicksum(choices) == selected[index])

  model.addConstr(selected.sum() <= maximum_states)
  for word in range(1, row_count):
    model.addConstr(
      1
      + gp.quicksum(((word >> bit) & 1) * raw[bit]
                    for bit in range(width))
      + gp.quicksum(
        function.values[word] * weights[index]
        for index, function in enumerate(functions)
        if function.values[word]
      )
      - modulus * quotients[word - 1]
      == targets[word]
    )
  # Feasibility at the requested state ceiling; a secondary objective favors
  # fewer nodes and makes any incumbent directly interpretable.
  model.setObjective(selected.sum(), gp.GRB.MINIMIZE)
  if incumbent is not None and len(incumbent["indices"]) <= maximum_states:
    incumbent_indices = set(incumbent["indices"])
    for bit in range(width):
      raw[bit].Start = incumbent["raw_weights"][bit]
    for index in range(len(functions)):
      value = int(incumbent["weights"].get(index, 0))
      weights[index].Start = value
      selected[index].Start = int(index in incumbent_indices)
    for (index, parent), choice in implementation_variables.items():
      choice.Start = int(
        index in incumbent_indices and parent in incumbent_indices
      )
    for word in range(1, row_count):
      represented = 1 + sum(
        ((word >> bit) & 1) * incumbent["raw_weights"][bit]
        for bit in range(width)
      ) + sum(
        functions[index].values[word] * weight
        for index, weight in incumbent["weights"].items()
      )
      difference = represented - targets[word]
      if difference % modulus:
        raise AssertionError("incumbent start does not satisfy identity")
      quotients[word - 1].Start = difference // modulus
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started

  if model.Status == gp.GRB.INFEASIBLE:
    status = "unsat"
  elif model.SolCount:
    status = "sat"
  else:
    status = "unknown"
  chosen = []
  left_basis = []
  raw_weights = []
  if model.SolCount:
    raw_weights = [int(round(raw[bit].X)) for bit in range(width)]
    left_basis.extend(raw_weights)
    for index, function in enumerate(functions):
      weight = int(round(weights[index].X))
      if not weight:
        continue
      parent = None
      if not function.direct:
        parent = next(
          parent_index
          for parent_index in function.parent_options
          if implementation_variables[index, parent_index].X > 0.5
        )
      chosen.append({
        "index": index,
        "name": function.name,
        "weight": weight,
        "direct": function.direct,
        "parent_index": parent,
        "parent_name": functions[parent].name if parent is not None else None,
      })
      left_basis.append(weight)

  verified = bool(model.SolCount)
  if verified:
    chosen_indices = [item["index"] for item in chosen]
    verified = all(
      (
        1
        + sum(((word >> bit) & 1) * raw_weights[bit]
              for bit in range(width))
        + sum(functions[index].values[word]
              * int(round(weights[index].X))
              for index in chosen_indices)
      ) % modulus == targets[word]
      for word in range(row_count)
    )
    selected_indices = {
      index for index in range(len(functions)) if selected[index].X > 0.5
    }
    verified = verified and all(
      item["direct"] or item["parent_index"] in selected_indices
      for item in chosen
    )

  result = {
    "format": "cryptoqubo.dyadic-majority-dag-basis.v1",
    "exponent": exponent,
    "modulus": modulus,
    "right_width": width,
    "maximum_input_index": maximum_input_index,
    "direct_functions": direct_count,
    "nested_functions": len(functions) - direct_count,
    "dictionary_size": len(functions),
    "maximum_states": maximum_states,
    "include_incumbent": include_incumbent,
    "incumbent_states": (
      len(incumbent["indices"]) if incumbent is not None else None
    ),
    "status": status,
    "verified": bool(verified),
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "objective_bound": (
      float(model.ObjBound)
      if model.Status != gp.GRB.INFEASIBLE else None
    ),
    "selected_states": len(chosen) if model.SolCount else None,
    "total_radix_variables": (
      2 * width + len(chosen) if model.SolCount else None
    ),
    "left_offset": 1 if model.SolCount else None,
    "left_basis": left_basis,
    "right_offset": 1,
    "right_basis": [1 << (bit + 1) for bit in range(width)],
    "chosen": chosen,
  }
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--maximum-states", type=int, required=True)
  parser.add_argument("--maximum-input-index", type=int)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--include-incumbent", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = solve(
    args.exponent,
    args.maximum_states,
    args.timeout,
    args.threads,
    args.seed,
    args.maximum_input_index,
    args.include_incumbent,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: result[key] for key in (
    "exponent", "dictionary_size", "maximum_states", "status",
    "verified", "selected_states", "total_radix_variables", "seconds",
    "nodes", "objective_bound",
  )}))


if __name__ == "__main__":
  main()
