#!/usr/bin/env python3
"""Jointly synthesize a non-symmetric relation cell and dyadic radix chart.

The older window searches first chose a Boolean relation cell and only then
asked whether its exposed outputs completed the affine inverse chart.  This
model removes that separation.  For a fixed dependency-closed cut and a fixed
set of cell inputs it chooses, in one exact MILP:

* the complete deterministic truth table of a multi-output Boolean cell;
* an integer ideal-QUBO separator for that truth table; and
* the affine weights and offset decoding inverse modulo ``2**r``.

Every incumbent is independently checked over the complete local truth table
and over every odd residue before it is reported.  ``unsat`` is exact only
inside the stated coefficient bound and fixed cut/input window; a time limit
is always reported as ``unknown``.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys
import time
from typing import Sequence

import numpy as np
from scipy.optimize import linprog


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.derive_dyadic_quadratic_gate_lift import Signal, verify
from scripts.enumerate_vector_output_q2_cells import feature_row
from scripts.search_dyadic_majority_cut_rewrites import (
  _build_verified_source, _closure_correct_removals,
)
from scripts.search_dyadic_vector_cell_windows import _remap_survivors


def _truth_column(values: Sequence[int]) -> int:
  return sum(int(value) << row for row, value in enumerate(values))


def _local_pattern(
    survivor_columns: Sequence[int], input_indices: Sequence[int], row: int,
) -> int:
  return sum(
    ((survivor_columns[index] >> row) & 1) << bit
    for bit, index in enumerate(input_indices)
  )


def _cell_energy(
    coefficients: Sequence[int], input_word: int, output_word: int,
    input_count: int, output_count: int,
) -> int:
  bits = tuple((input_word >> bit) & 1 for bit in range(input_count)) + tuple(
    (output_word >> bit) & 1 for bit in range(output_count)
  )
  return sum(
    coefficient * feature
    for coefficient, feature in zip(coefficients, feature_row(bits))
  )


def verify_cell(
    truth_words: Sequence[int], coefficients: Sequence[int],
    input_count: int, output_count: int,
) -> None:
  expected = 1 << input_count
  if len(truth_words) != expected:
    raise AssertionError("cell truth table has the wrong number of rows")
  for input_word in range(expected):
    chosen = int(truth_words[input_word])
    for output_word in range(1 << output_count):
      energy = _cell_energy(
        coefficients, input_word, output_word, input_count, output_count,
      )
      if output_word == chosen and energy != 0:
        raise AssertionError("chosen cell output is not zero energy")
      if output_word != chosen and energy < 1:
        raise AssertionError("unchosen cell output is not separated")


def exact_cell_separator(
    truth_words: Sequence[int], input_count: int, output_count: int,
) -> tuple[int, ...] | None:
  """Recover and exactly verify an integer separator from an LP-feasible map."""
  rows = tuple(itertools.product(
    (0, 1), repeat=input_count + output_count,
  ))
  features = np.asarray(tuple(feature_row(row) for row in rows), dtype=float)
  valid = np.asarray([
    sum(row[input_count + bit] << bit for bit in range(output_count))
    == truth_words[sum(row[bit] << bit for bit in range(input_count))]
    for row in rows
  ], dtype=bool)
  solved = linprog(
    np.zeros(features.shape[1]),
    A_ub=-features[~valid], b_ub=-np.ones((~valid).sum()),
    A_eq=features[valid], b_eq=np.zeros(valid.sum()),
    bounds=[(None, None)] * features.shape[1], method="highs",
  )
  if not solved.success:
    return None
  rationals = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in solved.x
  )
  denominator = math.lcm(*(value.denominator for value in rationals))
  integers = [
    value.numerator * (denominator // value.denominator)
    for value in rationals
  ]
  divisor = math.gcd(*integers)
  if divisor:
    integers = [value // divisor for value in integers]
  result = tuple(integers)
  verify_cell(truth_words, result, input_count, output_count)
  return result


def exact_quadratic_farkas_core(
    truth_words: Sequence[int], input_count: int, output_count: int,
    active_patterns: Sequence[int] | None = None,
) -> tuple[int, ...]:
  """Return an exactly certified partial truth-table obstruction.

  For invalid rows use ``-phi*q <= -1`` and for selected valid rows use
  ``phi*q = 0``.  Farkas multipliers ``y>=0,z`` satisfying
  ``y*A_ub + z*A_eq = 0`` and ``sum(y)=1`` prove ``0 <= -1``.  Only patterns
  with nonzero multipliers are needed, so preserving their selected output
  words preserves the contradiction.
  """
  active = (set(range(1 << input_count)) if active_patterns is None
            else set(map(int, active_patterns)))
  if not active:
    raise AssertionError("an empty partial map cannot be infeasible")
  rows = tuple(itertools.product(
    (0, 1), repeat=input_count + output_count,
  ))
  features = tuple(tuple(map(int, feature_row(row))) for row in rows)
  valid_rows = []
  invalid_rows = []
  for row, feature in zip(rows, features):
    pattern = sum(row[bit] << bit for bit in range(input_count))
    if pattern not in active:
      continue
    word = sum(
      row[input_count + bit] << bit for bit in range(output_count)
    )
    if word == truth_words[pattern]:
      valid_rows.append((pattern, feature))
    else:
      invalid_rows.append((pattern, tuple(-value for value in feature)))
  feature_count = len(features[0])
  inequalities = len(invalid_rows)
  equalities = len(valid_rows)
  variable_count = inequalities + 2 * equalities
  certificate_matrix = []
  for feature_index in range(feature_count):
    certificate_matrix.append([
      *[row[1][feature_index] for row in invalid_rows],
      *[row[1][feature_index] for row in valid_rows],
      *[-row[1][feature_index] for row in valid_rows],
    ])
  certificate_matrix.append([
    *([1] * inequalities), *([0] * (2 * equalities)),
  ])
  solved = linprog(
    np.zeros(variable_count),
    A_eq=np.asarray(certificate_matrix, dtype=float),
    b_eq=np.asarray([0] * feature_count + [1], dtype=float),
    bounds=[(0, None)] * variable_count,
    method="highs",
  )
  if not solved.success:
    raise AssertionError("infeasible separator has no Farkas certificate")
  rational = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in solved.x
  )
  targets = [0] * feature_count + [1]

  def exact(candidate) -> bool:
    return (
      all(value >= 0 for value in candidate)
      and all(
        sum(Fraction(value) * weight
            for value, weight in zip(equation, candidate)) == target
        for equation, target in zip(certificate_matrix, targets)
      )
    )

  if not exact(rational):
    # HiGHS returns a sparse basic feasible solution.  Reconstruct that basic
    # support directly over Q instead of approximating each decimal
    # independently; at the 5x4 frontier the latter can miss equality by only
    # 1e-15 while the exact support system is nonsingular.
    import sympy as sp

    support = [index for index, value in enumerate(solved.x) if value > 1e-10]
    matrix = sp.Matrix([
      [equation[index] for index in support]
      for equation in certificate_matrix
    ])
    try:
      recovered, parameters = matrix.gauss_jordan_solve(sp.Matrix(targets))
    except ValueError as error:
      raise AssertionError(
        "Farkas basic support has no exact rational reconstruction"
      ) from error
    if parameters.rows:
      # A basic LP support should be determined.  Zero is the neutral exact
      # specialization if numerical degeneracy nevertheless left parameters.
      recovered = recovered.subs({symbol: 0 for symbol in recovered.free_symbols})
    rebuilt = [Fraction(0) for _ in solved.x]
    for index, value in zip(support, recovered):
      rebuilt[index] = Fraction(int(value.p), int(value.q))
    rational = tuple(rebuilt)
  if not exact(rational):
    raise AssertionError("rationalized Farkas certificate is not exact")
  y = rational[:inequalities]
  zplus = rational[inequalities:inequalities + equalities]
  zminus = rational[inequalities + equalities:]
  core = {
    pattern for multiplier, (pattern, _row) in zip(y, invalid_rows)
    if multiplier
  }
  core.update(
    pattern
    for plus, minus, (pattern, _row) in zip(zplus, zminus, valid_rows)
    if plus or minus
  )
  if not core:
    raise AssertionError("Farkas contradiction has an empty pattern core")
  return tuple(sorted(core))


def shrink_quadratic_farkas_core(
    truth_words: Sequence[int], core: Sequence[int],
    input_count: int, output_count: int,
) -> tuple[int, ...]:
  """Greedily delete patterns while retaining an exact rational obstruction."""
  current = tuple(sorted(set(map(int, core))))
  changed = True
  while changed:
    changed = False
    for pattern in current:
      trial = tuple(value for value in current if value != pattern)
      try:
        certified = exact_quadratic_farkas_core(
          truth_words, input_count, output_count, trial,
        )
      except AssertionError:
        continue
      current = certified
      changed = True
      break
  return current


def _seed_case(
    seed_path: Path, removal_index_override: int | None = None,
) -> dict:
  seed = json.loads(seed_path.read_text(encoding="utf-8"))
  best = seed.get("best_candidate")
  if not best:
    raise ValueError("seed does not contain a best_candidate")
  exponent = int(seed["exponent"])
  removal_count = int(seed["removal_count"])
  removal_index = (
    int(removal_index_override)
    if removal_index_override is not None else int(seed["removal_index"])
  )
  _current, _offset, source = _build_verified_source(exponent)
  removals = _closure_correct_removals(source, removal_count)
  if not 0 <= removal_index < len(removals):
    raise ValueError("seed removal index is outside the verified cut list")
  removed = removals[removal_index]
  survivors, survivor_source_indices = _remap_survivors(source, removed)
  input_indices = tuple(map(int, best["input_indices"]))
  if len(set(input_indices)) != len(input_indices):
    raise ValueError("cell inputs must be distinct")
  if any(index < 0 or index >= len(survivors) for index in input_indices):
    raise ValueError("cell input index lies outside the survivor list")
  return {
    "seed": seed,
    "best": best,
    "exponent": exponent,
    "removal_count": removal_count,
    "removal_index": removal_index,
    "removed": removed,
    "source": source,
    "survivors": survivors,
    "survivor_source_indices": survivor_source_indices,
    "input_indices": input_indices,
  }


def search(
    seed_path: Path,
    coefficient_bound: int,
    timeout: float,
    threads: int,
    output_count: int = 2,
    mip_focus: int = 1,
    input_indices_override: Sequence[int] | None = None,
    output_flag: bool = True,
    removal_index_override: int | None = None,
    integer_qubo: bool = False,
) -> dict:
  if coefficient_bound < 1:
    raise ValueError("coefficient bound must be positive")
  if output_count < 1:
    raise ValueError("output count must be positive")
  case = _seed_case(seed_path, removal_index_override)
  exponent = case["exponent"]
  input_indices = (
    tuple(map(int, input_indices_override))
    if input_indices_override is not None else case["input_indices"]
  )
  if len(input_indices) != len(case["input_indices"]):
    raise ValueError("input override must preserve the cell input count")
  if len(set(input_indices)) != len(input_indices):
    raise ValueError("input override contains a duplicate survivor")
  if any(index < 0 or index >= len(case["survivors"])
         for index in input_indices):
    raise ValueError("input override lies outside the survivor list")
  input_count = len(input_indices)
  survivors: list[Signal] = case["survivors"]
  modulus = 1 << exponent
  global_rows = 1 << (exponent - 1)
  input_words = 1 << input_count
  output_words = 1 << output_count
  survivor_columns = tuple(signal.column for signal in survivors)
  patterns = tuple(
    _local_pattern(survivor_columns, input_indices, row)
    for row in range(global_rows)
  )
  targets = tuple(
    pow(1 + 2 * row, -1, modulus) for row in range(global_rows)
  )

  import gurobipy as gp

  model = gp.Model("joint_dyadic_vector_cell")
  model.Params.OutputFlag = int(bool(output_flag))
  model.Params.Threads = max(1, int(threads))
  model.Params.TimeLimit = max(0.0, float(timeout))
  model.Params.MIPFocus = int(mip_focus)
  model.Params.Seed = 20260817

  choose = model.addVars(
    input_words, output_words, vtype=gp.GRB.BINARY, name="choose",
  )
  for pattern in range(input_words):
    model.addConstr(
      gp.quicksum(choose[pattern, word] for word in range(output_words)) == 1,
      name=f"function_{pattern}",
    )

  feature_count = len(feature_row((0,) * (input_count + output_count)))
  q = model.addVars(
    feature_count, lb=-coefficient_bound, ub=coefficient_bound,
    vtype=gp.GRB.INTEGER if integer_qubo else gp.GRB.CONTINUOUS, name="qubo",
  )
  for pattern in range(input_words):
    input_bits = tuple((pattern >> bit) & 1 for bit in range(input_count))
    for word in range(output_words):
      output_bits = tuple((word >> bit) & 1 for bit in range(output_count))
      features = feature_row(input_bits + output_bits)
      energy = gp.quicksum(
        feature * q[index]
        for index, feature in enumerate(features) if feature
      )
      model.addGenConstrIndicator(
        choose[pattern, word], True, energy == 0,
        name=f"zero_{pattern}_{word}",
      )
      model.addGenConstrIndicator(
        choose[pattern, word], False, energy >= 1,
        name=f"gap_{pattern}_{word}",
      )

  offset = model.addVar(lb=0, ub=modulus - 1, vtype=gp.GRB.INTEGER,
                        name="offset")
  survivor_weight = model.addVars(
    len(survivors), lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="survivor_weight",
  )
  output_weight = model.addVars(
    output_count, lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="output_weight",
  )
  output_bit = model.addVars(
    input_words, output_count, vtype=gp.GRB.BINARY, name="output_bit",
  )
  contribution = model.addVars(
    input_words, output_count, lb=0, ub=modulus - 1,
    vtype=gp.GRB.INTEGER, name="contribution",
  )
  for pattern in range(input_words):
    for bit in range(output_count):
      model.addConstr(
        output_bit[pattern, bit] == gp.quicksum(
          choose[pattern, word]
          for word in range(output_words) if (word >> bit) & 1
        ),
      )
      model.addConstr(contribution[pattern, bit] <= output_weight[bit])
      model.addConstr(
        contribution[pattern, bit]
        <= (modulus - 1) * output_bit[pattern, bit]
      )
      model.addConstr(
        contribution[pattern, bit] >= output_weight[bit]
        - (modulus - 1) * (1 - output_bit[pattern, bit])
      )

  quotient_bound = len(survivors) + output_count + 1
  quotient = model.addVars(
    global_rows, lb=0, ub=quotient_bound,
    vtype=gp.GRB.INTEGER, name="quotient",
  )
  for row, pattern in enumerate(patterns):
    represented = offset + gp.quicksum(
      survivor_weight[index]
      for index, column in enumerate(survivor_columns)
      if (column >> row) & 1
    ) + gp.quicksum(
      contribution[pattern, bit] for bit in range(output_count)
    )
    model.addConstr(
      represented - modulus * quotient[row] == targets[row],
      name=f"decode_{row}",
    )

  # Avoid reporting a nominal two-output cell whose chart discards an output.
  for bit in range(output_count):
    model.addConstr(output_weight[bit] >= 1)

  # Seed the exact symmetric near miss while leaving every truth row free.
  best = case["best"]
  by_weight = tuple(best["cell"].get("output_words_by_weight", ()))
  if len(by_weight) == input_count + 1:
    for pattern in range(input_words):
      chosen = by_weight[pattern.bit_count()]
      for word in range(output_words):
        choose[pattern, word].Start = int(word == chosen)
  old_q = best["cell"].get("coefficient_vector", ())
  if len(old_q) == feature_count and max(map(abs, old_q), default=0) <= coefficient_bound:
    for index, value in enumerate(old_q):
      q[index].Start = int(value)

  model.setObjective(0.0)
  started = time.monotonic()
  model.optimize()
  elapsed = time.monotonic() - started

  has_incumbent = model.SolCount > 0
  result = None
  if has_incumbent:
    truth_words = tuple(
      max(range(output_words), key=lambda word: choose[pattern, word].X)
      for pattern in range(input_words)
    )
    coefficients = exact_cell_separator(
      truth_words, input_count, output_count,
    )
    if coefficients is None:
      raise AssertionError("joint incumbent has no exact rational separator")
    output_columns = tuple(
      _truth_column(
        (truth_words[patterns[row]] >> bit) & 1
        for row in range(global_rows)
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
      Signal(
        f"joint_cell_y{bit}", column, exposed_weights[bit],
        "joint_nonsymmetric_vector_output", tuple(input_indices), (),
      )
      for bit, column in enumerate(output_columns)
    )
    decoded_offset = int(round(offset.X))
    verify(exponent, decoded_offset, decoded)
    result = {
      "truth_words": list(truth_words),
      "coefficient_vector": list(coefficients),
      "maximum_absolute_coefficient": max(map(abs, coefficients)),
      "nnz": sum(value != 0 for value in coefficients),
      "input_indices": list(input_indices),
      "input_names": [survivors[index].name for index in input_indices],
      "output_columns": list(output_columns),
      "offset": decoded_offset,
      "signals": [asdict(signal) for signal in decoded],
      "radix_variables": 2 * (exponent - 1) + sum(
        signal.kind != "input" for signal in decoded
      ),
    }

  if has_incumbent:
    status = "sat"
  elif model.Status == gp.GRB.INFEASIBLE:
    status = "unsat_within_fixed_window_and_bound"
  else:
    status = "unknown"
  return {
    "format": "cryptoqubo.joint-dyadic-vector-cell.v1",
    "status": status,
    "verified": result is not None,
    "seed": str(seed_path),
    "exponent": exponent,
    "removal_count": case["removal_count"],
    "removal_index": case["removal_index"],
    "removed_indices": list(case["removed"]),
    "removed_names": [case["source"][index].name for index in case["removed"]],
    "survivor_source_indices": case["survivor_source_indices"],
    "input_count": input_count,
    "output_count": output_count,
    "coefficient_bound": coefficient_bound,
    "qubo_domain": "integer" if integer_qubo else "continuous_rational",
    "model_status": int(model.Status),
    "solution_count": int(model.SolCount),
    "node_count": float(model.NodeCount),
    "seconds": elapsed,
    "result": result,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--seed", type=Path, required=True)
  parser.add_argument("--coefficient-bound", type=int, default=64)
  parser.add_argument("--timeout", type=float, default=600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--output-count", type=int, default=2)
  parser.add_argument("--mip-focus", type=int, default=1)
  parser.add_argument(
    "--input-indices", default="",
    help="optional comma-separated survivor indices replacing the seed window",
  )
  parser.add_argument("--quiet", action="store_true")
  parser.add_argument("--removal-index", type=int)
  parser.add_argument("--integer-qubo", action="store_true")
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  payload = search(
    args.seed, args.coefficient_bound, args.timeout, args.threads,
    args.output_count, args.mip_focus,
    tuple(map(int, args.input_indices.split(",")))
    if args.input_indices else None,
    not args.quiet,
    args.removal_index,
    args.integer_qubo,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({key: payload[key] for key in (
    "status", "verified", "exponent", "removal_index", "node_count",
    "seconds",
  )}))


if __name__ == "__main__":
  main()
