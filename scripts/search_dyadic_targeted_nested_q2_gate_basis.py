#!/usr/bin/env python3
"""Search a five-state dyadic chart with targeted nested max-Q2 gates.

The direct layer is the complete nonlinear three-input duplicated-output Q2
alphabet.  The nested layer composes that same alphabet with one of the six
majority states in the known 24-variable modulus-1024 chart.  Closure is
charged exactly: a nested state can be selected only when its parent state is
also selected, and a shared parent is counted once.

This tests the smallest structurally informed extension after the exhaustive
majority-only five-state UNSAT.  It is not a search over arbitrary DAGs.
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

from scripts.enumerate_duplicated_output_q2_gadgets import function_value
from scripts.search_dyadic_q2_gate_basis import (
  DEFAULT_CENSUS,
  gate_dictionary,
)


R10_PARENT_TRIPLES = (
  (0, 1, 2), (0, 1, 3), (0, 1, 4),
  (0, 1, 5), (0, 2, 3), (0, 2, 4),
)


def build_dictionary(
    exponent: int,
    census_path: Path = DEFAULT_CENSUS,
    maximum_input_index: int | None = None,
) -> tuple[list[tuple[int, ...]], list[dict], int]:
  width = exponent - 1
  active_width = (
    width if maximum_input_index is None
    else min(width, maximum_input_index + 1)
  )
  direct_columns, direct_metadata = gate_dictionary(
    exponent, census_path, maximum_input_index,
  )
  columns = list(direct_columns)
  metadata = [dict(item, direct=True, parent_options=[]) for item in direct_metadata]
  direct_count = len(columns)
  index_by_values = {values: index for index, values in enumerate(columns)}
  census = json.loads(census_path.read_text(encoding="utf-8"))
  gate_records = [
    record for record in census["records"]
    if record["status"] == "sat"
    and record["npn_canonical_code"] in (3, 23)
  ]
  row_count = 1 << width
  parent_indices = []
  for triple in R10_PARENT_TRIPLES:
    if max(triple) >= active_width:
      continue
    parent_values = tuple(
      int(sum((word >> bit) & 1 for bit in triple) >= 2)
      for word in range(row_count)
    )
    parent_indices.append(index_by_values[parent_values])

  nested_by_values: dict[tuple[int, ...], dict] = {}
  for parent_index in parent_indices:
    parent = columns[parent_index]
    for first, second in itertools.combinations(range(active_width), 2):
      for gate_record in gate_records:
        code = gate_record["function_code"]
        values = tuple(
          function_value(code, (
            (word >> first) & 1,
            (word >> second) & 1,
            parent[word],
          ))
          for word in range(row_count)
        )
        if values in index_by_values:
          continue
        record = nested_by_values.setdefault(values, {
          "name": f"F{code}(y{first},y{second},state{parent_index})",
          "function_code": code,
          "npn_class": gate_record["npn_canonical_code"],
          "inputs": [first, second],
          "parents": set(),
        })
        record["parents"].add(parent_index)
  for values, record in nested_by_values.items():
    index_by_values[values] = len(columns)
    columns.append(values)
    metadata.append({
      "name": record["name"],
      "function_code": record["function_code"],
      "npn_class": record["npn_class"],
      "inputs": record["inputs"],
      "direct": False,
      "parent_options": sorted(record["parents"]),
    })
  return columns, metadata, direct_count


def solve(
    exponent: int,
    maximum_states: int,
    timeout: float,
    threads: int,
    seed: int,
    census_path: Path = DEFAULT_CENSUS,
    maximum_input_index: int | None = None,
) -> dict:
  import gurobipy as gp

  modulus = 1 << exponent
  width = exponent - 1
  row_count = 1 << width
  columns, metadata, direct_count = build_dictionary(
    exponent, census_path, maximum_input_index,
  )
  targets = tuple(
    pow(1 + 2 * word, -1, modulus) for word in range(row_count)
  )
  model = gp.Model(f"dyadic_nested_q2_gate_r{exponent}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = timeout
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.PreSparsify = 1
  raw = model.addVars(width, lb=0, ub=modulus - 1,
                      vtype=gp.GRB.INTEGER, name="raw")
  weights = model.addVars(len(columns), lb=0, ub=modulus - 1,
                          vtype=gp.GRB.INTEGER, name="weight")
  selected = model.addVars(len(columns), vtype=gp.GRB.BINARY,
                           name="selected")
  quotient = model.addVars(
    row_count - 1, lb=-(width + maximum_states),
    ub=width + maximum_states, vtype=gp.GRB.INTEGER, name="quotient",
  )
  implementation = {}
  for index in range(len(columns)):
    model.addConstr(weights[index] <= (modulus - 1) * selected[index])
    model.addConstr(weights[index] >= selected[index])
  for index in range(direct_count, len(columns)):
    choices = []
    for parent in metadata[index]["parent_options"]:
      choice = model.addVar(vtype=gp.GRB.BINARY,
                            name=f"implementation[{index},{parent}]")
      model.addConstr(choice <= selected[parent])
      implementation[index, parent] = choice
      choices.append(choice)
    model.addConstr(gp.quicksum(choices) == selected[index])
  model.addConstr(selected.sum() <= maximum_states)
  for word in range(1, row_count):
    model.addConstr(
      1
      + gp.quicksum(((word >> bit) & 1) * raw[bit]
                    for bit in range(width))
      + gp.quicksum(columns[index][word] * weights[index]
                    for index in range(len(columns))
                    if columns[index][word])
      - modulus * quotient[word - 1]
      == targets[word]
    )
  model.setObjective(selected.sum(), gp.GRB.MINIMIZE)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started
  status = (
    "unsat" if model.Status == gp.GRB.INFEASIBLE
    else "sat" if model.SolCount
    else "unknown"
  )
  raw_weights = []
  chosen = []
  if model.SolCount:
    raw_weights = [int(round(raw[index].X)) for index in range(width)]
    for index, item in enumerate(metadata):
      weight = int(round(weights[index].X))
      if not weight:
        continue
      parent = None
      if index >= direct_count:
        parent = next(
          option for option in item["parent_options"]
          if implementation[index, option].X > 0.5
        )
      chosen.append({
        **item, "index": index, "weight": weight,
        "selected_parent": parent,
      })
  verified = bool(model.SolCount) and all(
    (
      1
      + sum(((word >> bit) & 1) * raw_weights[bit]
            for bit in range(width))
      + sum(columns[item["index"]][word] * item["weight"]
            for item in chosen)
    ) % modulus == targets[word]
    for word in range(row_count)
  )
  zero_witness_words = []
  if verified:
    left_width = width + len(chosen)
    for word in range(row_count):
      encoded = word
      for state, item in enumerate(chosen):
        encoded |= columns[item["index"]][word] << (width + state)
      encoded |= word << left_width
      zero_witness_words.append(encoded)
  result = {
    "format": "cryptoqubo.dyadic-targeted-nested-q2-gate-basis.v1",
    "exponent": exponent,
    "modulus": modulus,
    "right_width": width,
    "maximum_input_index": maximum_input_index,
    "direct_functions": direct_count,
    "nested_functions": len(columns) - direct_count,
    "dictionary_size": len(columns),
    "maximum_states": maximum_states,
    "status": status,
    "verified": verified,
    "seconds": elapsed,
    "nodes": float(model.NodeCount),
    "objective_bound": (
      float(model.ObjBound)
      if model.Status != gp.GRB.INFEASIBLE else None
    ),
    "selected_states": len(chosen) if model.SolCount else None,
    "total_radix_variables": 2 * width + len(chosen) if model.SolCount else None,
    "left_offset": 1 if model.SolCount else None,
    "left_basis": raw_weights + [item["weight"] for item in chosen],
    "right_offset": 1,
    "right_basis": [1 << (bit + 1) for bit in range(width)],
    "chosen": chosen,
    "zero_witness_words": zero_witness_words,
  }
  model.dispose()
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument("--maximum-states", type=int, required=True)
  parser.add_argument("--maximum-input-index", type=int)
  parser.add_argument("--census", type=Path, default=DEFAULT_CENSUS)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = solve(
    args.exponent, args.maximum_states, args.timeout, args.threads,
    args.seed, args.census, args.maximum_input_index,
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
