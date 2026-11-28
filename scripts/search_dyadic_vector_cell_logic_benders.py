#!/usr/bin/env python3
"""Logic-Benders synthesis of a dyadic affine chart and quadratic cell.

The master chooses a deterministic multi-output Boolean map whose exposed
coordinates complete a fixed dyadic inverse cut.  The theory oracle checks
quadratic graph separability by exact rational LP recovery.  Infeasible maps
are removed together with their output-complement/permutation orbit; feasible
maps are converted to an integer QUBO and exhaustively verified.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
import itertools
import json
from pathlib import Path
import sys
import time
from typing import Sequence


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from scripts.search_joint_dyadic_vector_cell import (
  _local_pattern, _seed_case, _truth_column, exact_cell_separator,
  exact_quadratic_farkas_core, shrink_quadratic_farkas_core,
)


def output_orbit(words: Sequence[int], output_count: int) -> tuple[tuple[int, ...], ...]:
  """Safe affine-chart orbit: output permutations and bit complements."""
  result = set()
  for permutation in itertools.permutations(range(output_count)):
    for complement in range(1 << output_count):
      transformed = []
      for word in words:
        target = 0
        for new_bit, old_bit in enumerate(permutation):
          bit = ((int(word) >> old_bit) & 1) ^ ((complement >> new_bit) & 1)
          target |= bit << new_bit
        transformed.append(target)
      result.add(tuple(transformed))
  return tuple(sorted(result))


def certified_resume_decisions(
    path: Path, exponent: int, removed: Sequence[int], selected: Sequence[int],
    input_count: int, output_count: int,
) -> list[dict]:
  """Revalidate saved cuts over Q before importing them into the same window."""
  payload = json.loads(path.read_text(encoding="utf-8"))
  if (int(payload["exponent"]) != exponent
      or tuple(payload["removed_indices"]) != tuple(removed)
      or tuple(payload["input_indices"]) != tuple(selected)):
    raise ValueError("resume certificate belongs to a different dyadic window")
  result = []
  for decision in payload.get("decisions", ()):
    if decision.get("quadratically_feasible") or not decision.get("farkas_core_certified"):
      continue
    words = tuple(map(int, decision["truth_words"]))
    if len(words) != 1 << input_count or any(
        not 0 <= word < 1 << output_count for word in words):
      raise ValueError("saved truth table has the wrong dimensions")
    core = exact_quadratic_farkas_core(
      words, input_count, output_count, decision["farkas_core_patterns"],
    )
    result.append({**decision, "farkas_core_patterns": list(core),
                   "farkas_core_size": len(core), "revalidated_resume": True})
  return result


def search(
    seed_path: Path,
    input_indices: Sequence[int] | None,
    removal_index: int | None,
    timeout: float,
    threads: int,
    maximum_iterations: int,
    output_count: int = 2,
    resume_path: Path | None = None,
    solver_seed: int = 20260817,
    checkpoint_path: Path | None = None,
) -> dict:
  case = _seed_case(seed_path, removal_index)
  selected = tuple(map(int, input_indices)) if input_indices is not None \
    else case["input_indices"]
  if len(selected) != len(case["input_indices"]):
    raise ValueError("input window must preserve the seed input count")
  if len(set(selected)) != len(selected):
    raise ValueError("input window contains duplicate survivors")
  survivors: list[Signal] = case["survivors"]
  if any(index < 0 or index >= len(survivors) for index in selected):
    raise ValueError("input window lies outside the survivor list")
  exponent = case["exponent"]
  modulus = 1 << exponent
  global_rows = 1 << (exponent - 1)
  input_count = len(selected)
  input_words = 1 << input_count
  output_words = 1 << output_count
  columns = tuple(signal.column for signal in survivors)
  patterns = tuple(
    _local_pattern(columns, selected, row) for row in range(global_rows)
  )
  targets = tuple(
    pow(1 + 2 * row, -1, modulus) for row in range(global_rows)
  )

  import gurobipy as gp

  model = gp.Model("dyadic_vector_cell_logic_benders")
  model.Params.OutputFlag = 0
  model.Params.Threads = max(1, int(threads))
  model.Params.MIPFocus = 1
  model.Params.Seed = solver_seed
  model.Params.SoftMemLimit = 3.0
  choose = model.addVars(
    input_words, output_words, vtype=gp.GRB.BINARY, name="choose",
  )
  output_bit = model.addVars(
    input_words, output_count, vtype=gp.GRB.BINARY, name="output_bit",
  )
  for pattern in range(input_words):
    model.addConstr(gp.quicksum(
      choose[pattern, word] for word in range(output_words)
    ) == 1)
    for bit in range(output_count):
      model.addConstr(output_bit[pattern, bit] == gp.quicksum(
        choose[pattern, word]
        for word in range(output_words) if (word >> bit) & 1
      ))
  for bit in range(output_count):
    model.addConstr(gp.quicksum(
      output_bit[pattern, bit] for pattern in range(input_words)
    ) >= 1)
    model.addConstr(gp.quicksum(
      output_bit[pattern, bit] for pattern in range(input_words)
    ) <= input_words - 1)

  offset = model.addVar(lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER,
                        name="offset")
  survivor_weight = model.addVars(
    len(survivors), lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="survivor_weight",
  )
  output_weight = model.addVars(
    output_count, lb=1, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="output_weight",
  )
  contribution = model.addVars(
    input_words, output_count, lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="contribution",
  )
  for pattern in range(input_words):
    for bit in range(output_count):
      model.addConstr(contribution[pattern, bit] <= output_weight[bit])
      model.addConstr(
        contribution[pattern, bit] <= (modulus - 1) * output_bit[pattern, bit]
      )
      model.addConstr(
        contribution[pattern, bit] >= output_weight[bit]
        - (modulus - 1) * (1 - output_bit[pattern, bit])
      )
  quotient = model.addVars(
    global_rows, lb=0, ub=len(survivors) + output_count + 1,
    vtype=gp.GRB.INTEGER, name="quotient",
  )
  for row, pattern in enumerate(patterns):
    represented = offset + gp.quicksum(
      survivor_weight[index]
      for index, column in enumerate(columns) if (column >> row) & 1
    ) + gp.quicksum(
      contribution[pattern, bit] for bit in range(output_count)
    )
    model.addConstr(represented - modulus * quotient[row] == targets[row])

  best = case["best"]
  by_weight = tuple(best["cell"].get("output_words_by_weight", ()))
  if len(by_weight) == input_count + 1:
    for pattern in range(input_words):
      word = by_weight[pattern.bit_count()]
      for candidate in range(output_words):
        choose[pattern, candidate].Start = int(candidate == word)

  started = time.monotonic()
  decisions = []
  if resume_path is not None:
    decisions = certified_resume_decisions(
      resume_path, exponent, case["removed"], selected, input_count, output_count,
    )
    for decision in decisions:
      for transformed in output_orbit(decision["truth_words"], output_count):
        model.addConstr(gp.quicksum(
          choose[pattern, transformed[pattern]]
          for pattern in decision["farkas_core_patterns"]
        ) <= len(decision["farkas_core_patterns"]) - 1)
  resumed_decisions = len(decisions)
  result = None
  exact_master_unsat = False
  uncertified_full_nogoods = 0

  def checkpoint():
    if checkpoint_path is None:
      return
    payload = {
      'format': 'cryptoqubo.dyadic-vector-cell-logic-benders.v1',
      'status': 'running', 'verified': False, 'seed': str(seed_path),
      'exponent': exponent, 'removal_index': case['removal_index'],
      'removed_indices': list(case['removed']), 'input_indices': list(selected),
      'maximum_iterations': maximum_iterations,
      'resumed_decisions': resumed_decisions, 'solver_seed': solver_seed,
      'completed_iterations': len(decisions),
      'uncertified_full_nogoods': uncertified_full_nogoods,
      'seconds': time.monotonic() - started,
      'decisions': decisions, 'result': None,
    }
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = checkpoint_path.with_suffix(checkpoint_path.suffix + '.tmp')
    temporary.write_text(json.dumps(payload, indent=2) + '\n', encoding='utf-8')
    temporary.replace(checkpoint_path)

  checkpoint()
  for iteration in range(resumed_decisions, maximum_iterations):
    remaining = timeout - (time.monotonic() - started) if timeout else 0.0
    if timeout and remaining <= 0:
      break
    model.Params.TimeLimit = max(0.01, remaining) if timeout else gp.GRB.INFINITY
    model.setObjective(0.0)
    model.optimize()
    if model.SolCount == 0:
      exact_master_unsat = model.Status == gp.GRB.INFEASIBLE
      break
    words = tuple(
      max(range(output_words), key=lambda word: choose[pattern, word].X)
      for pattern in range(input_words)
    )
    coefficients = exact_cell_separator(words, input_count, output_count)
    core_certified = True
    if coefficients is not None:
      core = ()
      raw_core_size = 0
    else:
      try:
        core = exact_quadratic_farkas_core(
          words, input_count, output_count,
        )
        raw_core_size = len(core)
        core = shrink_quadratic_farkas_core(
          words, core, input_count, output_count,
        )
      except AssertionError:
        # The fixed-chart separator LP is infeasible, but occasionally the
        # floating Farkas vector cannot be rationalized exactly.  Retain search
        # progress with the weakest possible full-map no-good.  This is safe
        # for finding and verifying a positive incumbent, but a later master
        # closure is not advertised as an exact UNSAT certificate.
        core = tuple(range(input_words))
        raw_core_size = len(core)
        core_certified = False
        uncertified_full_nogoods += 1
    orbit = output_orbit(words, output_count)
    decisions.append({
      "iteration": iteration,
      "quadratically_feasible": coefficients is not None,
      "orbit_size": len(orbit),
      "farkas_core_size": len(core),
      "farkas_raw_core_size": raw_core_size,
      "farkas_core_patterns": list(core),
      "farkas_core_certified": core_certified,
      "master_nodes": float(model.NodeCount),
      "master_seconds": float(model.Runtime),
      "truth_words": list(words),
    })
    checkpoint()
    print(json.dumps({'event': 'cell_decision', 'iteration': iteration,
                      'quadratically_feasible': coefficients is not None,
                      'certified_core_size': len(core) if core_certified else None,
                      'seconds': time.monotonic() - started}), flush=True)
    if coefficients is not None:
      output_columns = tuple(
        _truth_column(
          (words[patterns[row]] >> bit) & 1 for row in range(global_rows)
        )
        for bit in range(output_count)
      )
      weights = tuple(
        int(round(survivor_weight[index].X))
        for index in range(len(survivors))
      )
      exposed_weights = tuple(
        int(round(output_weight[bit].X)) for bit in range(output_count)
      )
      decoded = [
        Signal(signal.name, signal.column, weight, signal.kind,
               signal.inputs, signal.phases)
        for signal, weight in zip(survivors, weights)
      ]
      decoded.extend(
        Signal(f"benders_cell_y{bit}", column, exposed_weights[bit],
               "benders_nonsymmetric_vector_output", tuple(selected), ())
        for bit, column in enumerate(output_columns)
      )
      decoded_offset = int(round(offset.X))
      verify(exponent, decoded_offset, decoded)
      result = {
        "truth_words": list(words),
        "coefficient_vector": list(coefficients),
        "maximum_absolute_coefficient": max(map(abs, coefficients)),
        "nnz": sum(value != 0 for value in coefficients),
        "input_indices": list(selected),
        "input_names": [survivors[index].name for index in selected],
        "output_columns": list(output_columns),
        "offset": decoded_offset,
        "signals": [asdict(signal) for signal in decoded],
        "radix_variables": 2 * (exponent - 1) + sum(
          signal.kind != "input" for signal in decoded
        ),
      }
      break
    for transformed in orbit:
      model.addConstr(gp.quicksum(
        choose[pattern, transformed[pattern]] for pattern in core
      ) <= len(core) - 1)

  elapsed = time.monotonic() - started
  status = "sat" if result is not None else (
    "master_unsat" if exact_master_unsat and not uncertified_full_nogoods
    else "heuristic_master_closed" if exact_master_unsat else "unknown"
  )
  return {
    "format": "cryptoqubo.dyadic-vector-cell-logic-benders.v1",
    "status": status,
    "verified": result is not None,
    "seed": str(seed_path),
    "exponent": exponent,
    "removal_index": case["removal_index"],
    "removed_indices": list(case["removed"]),
    "input_indices": list(selected),
    "maximum_iterations": maximum_iterations,
    "resumed_decisions": resumed_decisions,
    "solver_seed": solver_seed,
    "completed_iterations": len(decisions),
    "uncertified_full_nogoods": uncertified_full_nogoods,
    "seconds": elapsed,
    "decisions": decisions,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--input-indices", default="")
  parser.add_argument("--removal-index", type=int)
  parser.add_argument("--timeout", type=float, default=300.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--maximum-iterations", type=int, default=1000)
  parser.add_argument("--output-count", type=int, default=2)
  parser.add_argument("--resume", type=Path)
  parser.add_argument("--solver-seed", type=int, default=20260817)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.seed,
    tuple(map(int, args.input_indices.split(",")))
    if args.input_indices else None,
    args.removal_index, args.timeout, args.threads,
    args.maximum_iterations, args.output_count, args.resume, args.solver_seed,
    args.output,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "exponent", "removal_index",
    "completed_iterations", "seconds",
  )}))


if __name__ == "__main__":
  main()
