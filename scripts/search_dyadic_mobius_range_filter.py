#!/usr/bin/env python3
"""Search an exact quadratic range filter for a dyadic Mobius leaf.

The solver-free dyadic leaf has zero energy on every odd inverse pair

    x * y == target (mod 2**r).

For factoring, only the inverse pairs in prescribed integer bands should
remain at zero.  This script searches for a second quadratic function F on
the *existing Mobius coordinates* such that

* F is globally nonnegative on the complete Boolean cube;
* F is zero on in-band inverse witnesses; and
* F is at least one on every other inverse witness.

Then H_mobius + F is a complete, range-safe factoring Hamiltonian without a
binary/radix adapter or additional variables.  Global nonnegativity is
certified by an exact Boolean quadratic minimization oracle.  Negative oracle
witnesses are returned to the coefficient master as CEGAR cuts.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time
from typing import Iterable, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2_sparse,
)


def quadratic_features(bits: Sequence[int]) -> np.ndarray:
  """Return ``(constant, linears, lexicographic pairs)`` for one word."""
  row = tuple(map(int, bits))
  return np.asarray((
    1,
    *row,
    *(row[first] * row[second]
      for first in range(len(row))
      for second in range(first + 1, len(row))),
  ), dtype=np.int8)


def filter_energy(coefficients: Sequence[int], bits: Sequence[int]) -> int:
  return int(quadratic_features(bits) @ np.asarray(coefficients, dtype=np.int64))


def _combined_metrics(
    variables: int,
    encoding: object,
    filter_coefficients: Sequence[int],
) -> dict:
  """Combine the sparse Mobius leaf and dense-order filter coefficients."""
  terms: dict[tuple[int, int], int] = {}
  for first, second, value in encoding.sparse_terms:
    key = (int(first), int(second))
    terms[key] = terms.get(key, 0) + int(value)
  position = 1
  for index in range(variables):
    terms[index, index] = terms.get((index, index), 0) + int(
      filter_coefficients[position]
    )
    position += 1
  for first in range(variables):
    for second in range(first + 1, variables):
      terms[first, second] = terms.get((first, second), 0) + int(
        filter_coefficients[position]
      )
      position += 1
  terms = {key: value for key, value in terms.items() if value}
  degree = [0] * variables
  incident = [0] * variables
  for (first, second), value in terms.items():
    if first == second:
      continue
    degree[first] += 1
    degree[second] += 1
    incident[first] += value
    incident[second] += value
  four_h = [
    2 * terms.get((index, index), 0) + incident[index]
    for index in range(variables)
  ]
  return {
    "combined_linear_nonzeros": sum(
      first == second for first, second in terms
    ),
    "combined_quadratic_nonzeros": sum(
      first != second for first, second in terms
    ),
    "combined_maximum_degree": max(degree, default=0),
    "combined_max_abs_qubo_coefficient": max(
      map(abs, terms.values()), default=0
    ),
    "combined_max_abs_four_times_ising_h": max(map(abs, four_h), default=0),
    "combined_max_abs_four_times_ising_j": max(
      (abs(value) for (first, second), value in terms.items()
       if first != second),
      default=0,
    ),
    "combined_constant": (
      int(encoding.sparse_constant) + int(filter_coefficients[0])
    ),
    "combined_sparse_terms": [
      [first, second, value]
      for (first, second), value in sorted(terms.items())
    ],
  }


def _graph_rows(
    exponent: int,
    target: int,
    minimum: int,
    maximum: int,
) -> tuple[object, tuple[tuple[int, ...], ...], tuple[bool, ...], object]:
  problem, encoding = direct_power_of_two_unit_product_qubo_q2_sparse(
    exponent, target
  )
  if encoding.nsubs:
    raise ValueError("the direct dyadic leaf unexpectedly uses auxiliaries")
  if not encoding.zero_witnesses:
    raise ValueError(
      "this exact search currently requires enumerated Mobius witnesses; "
      "use exponent <= 12"
    )
  rows = tuple(
    tuple(map(int, original))
    for _semantic, original, auxiliary in encoding.zero_witnesses
    if not auxiliary
  )
  labels = tuple(
    minimum <= int(semantic[0]) <= maximum
    and minimum <= int(semantic[1]) <= maximum
    for semantic, _original, _auxiliary in encoding.zero_witnesses
  )
  if not any(labels):
    raise ValueError("the target has no inverse pair in the requested bands")
  return problem, rows, labels, encoding


def _enumerated_band_rows(
    problem: object,
    minimum: int,
    maximum: int,
    limit: int,
) -> tuple[tuple[int, ...], ...]:
  """Enumerate every raw word whose two decoded residues lie in the band."""
  import itertools

  def side(basis: Sequence[int]) -> tuple[tuple[int, ...], ...]:
    return tuple(
      bits
      for bits in itertools.product((0, 1), repeat=len(basis))
      if minimum <= sum(
        bit * weight for bit, weight in zip(bits, basis)
      ) % problem.modulus <= maximum
    )

  left = side(problem.left_basis)
  right = side(problem.right_basis)
  if len(left) * len(right) > limit:
    raise ValueError(
      f"the band contains {len(left) * len(right):,} raw words; "
      f"enumeration limit is {limit:,}"
    )
  return tuple(first + second for first in left for second in right)


def _minimum_words(
    coefficients: Sequence[int],
    variables: int,
    *,
    threads: int,
    time_limit: float,
    seed: int,
    pool_size: int = 256,
) -> tuple[str, float | None, tuple[tuple[int, ...], ...]]:
  """Exactly minimize a fixed quadratic and return a batch of violations."""
  import gurobipy as gp

  model = gp.Model("dyadic_range_filter_oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = time_limit
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  bits = model.addMVar(variables, vtype=gp.GRB.BINARY, name="bit")
  pairs = []
  pair_coefficients = []
  coefficient_position = 1 + variables
  for first in range(variables):
    for second in range(first + 1, variables):
      coefficient = int(coefficients[coefficient_position])
      coefficient_position += 1
      if not coefficient:
        continue
      product = model.addVar(vtype=gp.GRB.BINARY, name=f"p_{first}_{second}")
      model.addConstr(product <= bits[first])
      model.addConstr(product <= bits[second])
      model.addConstr(product >= bits[first] + bits[second] - 1)
      pairs.append(product)
      pair_coefficients.append(coefficient)
  objective = gp.LinExpr(int(coefficients[0]))
  position = 1
  for index in range(variables):
    objective += int(coefficients[position]) * bits[index]
    position += 1
  for coefficient, product in zip(pair_coefficients, pairs):
    objective += coefficient * product
  model.setObjective(objective, gp.GRB.MINIMIZE)
  started = time.perf_counter()
  value = None
  words = []
  status = "optimal"
  for number in range(pool_size):
    remaining = time_limit - (time.perf_counter() - started)
    if remaining <= 0:
      status = "timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status != gp.GRB.OPTIMAL:
      status = {
        gp.GRB.TIME_LIMIT: "timeout",
        gp.GRB.INFEASIBLE: "infeasible",
      }.get(model.Status, f"gurobi_{model.Status}")
      break
    current_value = float(model.ObjVal)
    if value is None:
      value = current_value
    if current_value >= -1e-7:
      break
    word = tuple(int(round(item)) for item in bits.X.tolist())
    words.append(word)
    # Exclude this violating word and ask for the next-most-negative one.
    model.addConstr(gp.quicksum(
      (1 - bits[index]) if bit else bits[index]
      for index, bit in enumerate(word)
    ) >= 1, name=f"exclude_violation_{number}")
  model.dispose()
  return status, value, tuple(dict.fromkeys(words))


def _maximum_band_words(
    coefficients: Sequence[int],
    problem: object,
    minimum: int,
    maximum: int,
    *,
    threads: int,
    time_limit: float,
    seed: int,
    batch_size: int,
) -> tuple[str, float | None, tuple[tuple[int, ...], ...]]:
  """Maximize a fixed filter over every raw in-band operand word."""
  import gurobipy as gp

  variables = problem.n
  model = gp.Model("dyadic_range_filter_band_oracle")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  bits = model.addMVar(variables, vtype=gp.GRB.BINARY, name="bit")
  pair_variables = []
  pair_coefficients = []
  coefficient_position = 1 + variables
  for first in range(variables):
    for second in range(first + 1, variables):
      coefficient = int(coefficients[coefficient_position])
      coefficient_position += 1
      if not coefficient:
        continue
      product = model.addVar(vtype=gp.GRB.BINARY, name=f"p_{first}_{second}")
      model.addConstr(product <= bits[first])
      model.addConstr(product <= bits[second])
      model.addConstr(product >= bits[first] + bits[second] - 1)
      pair_variables.append(product)
      pair_coefficients.append(coefficient)

  split = len(problem.left_basis)
  for name, basis, start in (
      ("left", problem.left_basis, 0),
      ("right", problem.right_basis, split),
  ):
    raw = gp.quicksum(
      int(weight) * bits[start + index]
      for index, weight in enumerate(basis)
    )
    quotient = model.addVar(
      lb=0,
      ub=sum(map(int, basis)) // problem.modulus,
      vtype=gp.GRB.INTEGER,
      name=f"{name}_quotient",
    )
    residue = raw - problem.modulus * quotient
    model.addConstr(residue >= minimum)
    model.addConstr(residue <= maximum)

  objective = gp.LinExpr(float(coefficients[0]))
  position = 1
  for index in range(variables):
    objective += float(coefficients[position]) * bits[index]
    position += 1
  for coefficient, product in zip(pair_coefficients, pair_variables):
    objective += float(coefficient) * product
  model.setObjective(objective, gp.GRB.MAXIMIZE)

  started = time.perf_counter()
  value = None
  words = []
  status = "optimal"
  for number in range(batch_size):
    remaining = time_limit - (time.perf_counter() - started)
    if remaining <= 0:
      status = "timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status != gp.GRB.OPTIMAL:
      status = {
        gp.GRB.TIME_LIMIT: "timeout",
        gp.GRB.INFEASIBLE: "infeasible",
      }.get(model.Status, f"gurobi_{model.Status}")
      break
    current_value = float(model.ObjVal)
    if value is None:
      value = current_value
    if current_value <= 1e-7:
      break
    word = tuple(int(round(item)) for item in bits.X.tolist())
    words.append(word)
    model.addConstr(gp.quicksum(
      (1 - bits[index]) if bit else bits[index]
      for index, bit in enumerate(word)
    ) >= 1, name=f"exclude_band_violation_{number}")
  model.dispose()
  return status, value, tuple(dict.fromkeys(words))


def _continuous_graph_support(
    graph_features: np.ndarray,
    factor_indices: np.ndarray,
    other_indices: np.ndarray,
    coefficient_bound: int,
    support_limit: int,
    variable_closure: bool,
) -> tuple[tuple[int, ...], dict]:
  """Use a continuous L1 solve only to select candidate filter features."""
  from scipy.optimize import linprog
  from scipy.sparse import csr_matrix, eye, hstack, vstack

  feature_count = graph_features.shape[1]
  zero = csr_matrix((len(other_indices), feature_count))
  separation = hstack((
    -csr_matrix(graph_features[other_indices]), zero,
  ), format="csr")
  identity = eye(feature_count, format="csr")
  absolute = vstack((
    hstack((identity, -identity), format="csr"),
    hstack((-identity, -identity), format="csr"),
  ), format="csr")
  a_ub = vstack((separation, absolute), format="csr")
  b_ub = np.concatenate((
    -np.ones(len(other_indices)),
    np.zeros(2 * feature_count),
  ))
  a_eq = hstack((
    csr_matrix(graph_features[factor_indices]),
    csr_matrix((len(factor_indices), feature_count)),
  ), format="csr")
  objective = np.concatenate((
    np.zeros(feature_count), np.ones(feature_count),
  ))
  result = linprog(
    objective,
    A_ub=a_ub,
    b_ub=b_ub,
    A_eq=a_eq,
    b_eq=np.zeros(len(factor_indices)),
    bounds=(
      [(-coefficient_bound, coefficient_bound)] * feature_count
      + [(0, coefficient_bound)] * feature_count
    ),
    method="highs",
  )
  if not result.success:
    raise RuntimeError(f"continuous support solve failed: {result.message}")
  values = result.x[:feature_count]
  ranked = tuple(sorted(
    range(feature_count), key=lambda index: (-abs(values[index]), index)
  ))
  nonzero = tuple(index for index in ranked if abs(values[index]) > 1e-8)
  selected = nonzero[:support_limit]
  closure_variables: tuple[int, ...] = ()
  if variable_closure:
    # Decode only the selected QUBO feature indices.  Feature zero is the
    # constant, then come all linears and lexicographic pairs.
    variables = int((np.sqrt(8 * feature_count - 7) - 1) // 2)
    pairs = tuple(
      (first, second)
      for first in range(variables)
      for second in range(first + 1, variables)
    )
    used = set()
    for feature in selected:
      if 1 <= feature <= variables:
        used.add(feature - 1)
      elif feature > variables:
        used.update(pairs[feature - 1 - variables])
    closure_variables = tuple(sorted(used))
    selected = tuple((
      0,
      *(1 + variable for variable in closure_variables),
      *(
        1 + variables
        + first * (2 * variables - first - 1) // 2
        + second - first - 1
        for position, first in enumerate(closure_variables)
        for second in closure_variables[position + 1:]
      ),
    ))
  return selected, {
    "continuous_l1": float(result.fun),
    "continuous_nonzeros": len(nonzero),
    "continuous_selected": len(selected),
    "continuous_variable_closure": variable_closure,
    "continuous_closure_variables": list(closure_variables),
    "continuous_support": list(nonzero),
    "continuous_coefficients_on_support": [
      float(values[index]) for index in nonzero
    ],
  }


def search_range_filter(
    exponent: int,
    target: int,
    factor_bits: int,
    coefficient_bound: int,
    *,
    threads: int = 4,
    master_time_limit: float = 300.0,
    oracle_time_limit: float = 300.0,
    maximum_iterations: int = 256,
    seed: int = 1,
    initial_cuts: Iterable[Sequence[int]] = (),
    minimize_l1: bool = True,
    oracle_batch_size: int = 256,
    continuous_support_limit: int | None = None,
    continuous_variable_closure: bool = False,
    all_band_zero_limit: int | None = None,
    band_zero_oracle: bool = False,
    separable_filter: bool = False,
) -> dict:
  """Run the exact range-filter master/oracle loop."""
  import gurobipy as gp

  if exponent != 2 * factor_bits:
    raise ValueError("the current probe expects a balanced 2m-bit modulus")
  minimum = (1 << (factor_bits - 1)) + 1
  maximum = (1 << factor_bits) - 1
  problem, rows, labels, encoding = _graph_rows(
    exponent, target, minimum, maximum
  )
  variables = problem.n
  feature_count = 1 + variables + variables * (variables - 1) // 2
  graph_features = np.asarray(
    [quadratic_features(row) for row in rows], dtype=np.int8
  )
  factor_indices = np.flatnonzero(np.asarray(labels, dtype=bool))
  other_indices = np.flatnonzero(~np.asarray(labels, dtype=bool))
  support_metadata = None
  active_features = tuple(range(feature_count))
  if separable_filter:
    split = len(problem.left_basis)
    active_features = tuple((
      0,
      *(1 + index for index in range(variables)),
      *(
        1 + variables
        + first * (2 * variables - first - 1) // 2
        + second - first - 1
        for first in range(variables)
        for second in range(first + 1, variables)
        if (first < split) == (second < split)
      ),
    ))
  if continuous_support_limit is not None:
    active_features, support_metadata = _continuous_graph_support(
      graph_features,
      factor_indices,
      other_indices,
      coefficient_bound,
      continuous_support_limit,
      continuous_variable_closure,
    )
    if not active_features:
      raise RuntimeError("continuous support detector selected no features")
  active_array = np.asarray(active_features, dtype=int)
  active_graph_features = graph_features[:, active_array]

  model = gp.Model("dyadic_mobius_range_filter_master")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.TimeLimit = master_time_limit
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  coefficients = model.addMVar(
    len(active_features),
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="coefficient",
  )
  magnitudes = model.addMVar(
    len(active_features), lb=0, ub=coefficient_bound,
    vtype=gp.GRB.CONTINUOUS, name="absolute_coefficient",
  )
  model.addConstr(magnitudes >= coefficients)
  model.addConstr(magnitudes >= -coefficients)
  model.addMConstr(
    active_graph_features[factor_indices], coefficients, gp.GRB.EQUAL,
    np.zeros(len(factor_indices)), name="factor_zero",
  )
  model.addMConstr(
    active_graph_features[other_indices], coefficients, gp.GRB.GREATER_EQUAL,
    np.ones(len(other_indices)), name="other_inverse_positive",
  )
  band_rows: tuple[tuple[int, ...], ...] = ()
  if all_band_zero_limit is not None:
    band_rows = _enumerated_band_rows(
      problem, minimum, maximum, all_band_zero_limit
    )
    band_features = np.asarray(
      [quadratic_features(row)[active_array] for row in band_rows],
      dtype=np.int8,
    )
    model.addMConstr(
      band_features,
      coefficients,
      gp.GRB.EQUAL,
      np.zeros(len(band_rows)),
      name="all_band_words_zero",
    )
  # The all-zero word is an inexpensive first global nonnegativity cut.
  if 0 in active_features:
    model.addConstr(
      coefficients[active_features.index(0)] >= 0,
      name="zero_word_nonnegative",
    )
  model.setObjective(
    magnitudes.sum() if minimize_l1 else 0.0,
    gp.GRB.MINIMIZE,
  )

  started = time.perf_counter()
  cuts: list[tuple[int, ...]] = []
  initial_cut_count = 0
  for number, raw_word in enumerate(initial_cuts):
    word = tuple(map(int, raw_word))
    if len(word) != variables or any(bit not in (0, 1) for bit in word):
      raise ValueError("an initial global cut is not a Boolean model word")
    if word in cuts:
      continue
    cuts.append(word)
    initial_cut_count += 1
    model.addConstr(
      quadratic_features(word)[active_array] @ coefficients >= 0,
      name=f"initial_global_nonnegative_{number}",
    )
  incumbent: tuple[int, ...] = ()
  oracle_status = "not_run"
  oracle_minimum = None
  band_oracle_status = "not_run"
  band_oracle_maximum = None
  band_cuts: list[tuple[int, ...]] = []
  status = "iteration_limit"
  for iteration in range(maximum_iterations):
    remaining = master_time_limit - (time.perf_counter() - started)
    if remaining <= 0:
      status = "master_timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if not model.SolCount:
      status = (
        "unsat_within_bound"
        if model.Status == gp.GRB.INFEASIBLE else "master_timeout"
      )
      break
    active_incumbent = tuple(
      int(round(value)) for value in coefficients.X.tolist()
    )
    expanded = [0] * feature_count
    for index, value in zip(active_features, active_incumbent):
      expanded[index] = value
    incumbent = tuple(expanded)
    oracle_status, oracle_minimum, violating_words = _minimum_words(
      incumbent,
      variables,
      threads=threads,
      time_limit=oracle_time_limit,
      seed=seed + iteration,
      pool_size=oracle_batch_size,
    )
    if oracle_status != "optimal":
      status = "oracle_timeout"
      break
    if oracle_minimum is not None and oracle_minimum < -1e-7:
      new_words = tuple(word for word in violating_words if word not in cuts)
      if not new_words:
        status = "stalled"
        break
      for number, word in enumerate(new_words):
        cuts.append(word)
        model.addConstr(
          quadratic_features(word)[active_array] @ coefficients >= 0,
          name=f"global_nonnegative_{iteration}_{number}",
        )
      continue
    if band_zero_oracle:
      band_oracle_status, band_oracle_maximum, violating_band_words = (
        _maximum_band_words(
          incumbent,
          problem,
          minimum,
          maximum,
          threads=threads,
          time_limit=oracle_time_limit,
          seed=seed + 10000 + iteration,
          batch_size=oracle_batch_size,
        )
      )
      if band_oracle_status != "optimal":
        status = "band_oracle_timeout"
        break
      if band_oracle_maximum is not None and band_oracle_maximum > 1e-7:
        new_band_words = tuple(
          word for word in violating_band_words if word not in band_cuts
        )
        if not new_band_words:
          status = "band_stalled"
          break
        for number, word in enumerate(new_band_words):
          band_cuts.append(word)
          model.addConstr(
            quadratic_features(word)[active_array] @ coefficients == 0,
            name=f"band_zero_{iteration}_{number}",
          )
        continue
    status = "sat"
    break

  runtime = time.perf_counter() - started
  model.dispose()
  graph_energies = (
    graph_features @ np.asarray(incumbent, dtype=np.int64)
    if incumbent else np.asarray([], dtype=np.int64)
  )
  base_terms = tuple(encoding.sparse_terms)
  payload = {
    "schema": "cryptoqubo.dyadic-mobius-range-filter.v1",
    "exponent": exponent,
    "target": target,
    "factor_bits": factor_bits,
    "factor_minimum": minimum,
    "factor_maximum": maximum,
    "mobius_variables": variables,
    "mobius_sparse_terms": len(base_terms),
    "mobius_max_abs_coefficient": max(
      (abs(int(term[2])) for term in base_terms), default=0
    ),
    "inverse_graph_rows": len(rows),
    "factor_graph_rows": len(factor_indices),
    "all_band_zero_rows": len(band_rows),
    "all_band_zero_required": all_band_zero_limit is not None,
    "band_zero_oracle_required": band_zero_oracle,
    "separable_filter": separable_filter,
    "coefficient_bound": coefficient_bound,
    "minimize_l1": minimize_l1,
    "oracle_batch_size": oracle_batch_size,
    "active_filter_features": len(active_features),
    "active_filter_feature_indices": list(active_features),
    "support_detector": support_metadata,
    "status": status,
    "iterations": iteration + 1,
    "initial_global_cuts": initial_cut_count,
    "new_global_cuts": len(cuts) - initial_cut_count,
    "global_cuts": len(cuts),
    "global_cut_words": [list(word) for word in cuts],
    "oracle_status": oracle_status,
    "oracle_minimum": oracle_minimum,
    "band_oracle_status": band_oracle_status,
    "band_oracle_maximum": band_oracle_maximum,
    "band_zero_cuts": len(band_cuts),
    "band_zero_cut_words": [list(word) for word in band_cuts],
    "runtime_seconds": runtime,
    "filter_coefficients": list(incumbent),
    "filter_max_abs_coefficient": (
      max(map(abs, incumbent), default=0) if incumbent else None
    ),
    "filter_nonzeros": (
      sum(value != 0 for value in incumbent) if incumbent else None
    ),
    "factor_graph_energies": (
      graph_energies[factor_indices].astype(int).tolist()
      if incumbent else []
    ),
    "minimum_other_graph_energy": (
      int(graph_energies[other_indices].min())
      if incumbent and len(other_indices) else None
    ),
    "proof": (
      "exact global Boolean minimum and complete enumerated inverse graph"
      if status == "sat" else "incomplete"
    ),
  }
  if incumbent:
    payload.update(_combined_metrics(variables, encoding, incumbent))
  return payload


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--exponent", type=int, required=True)
  parser.add_argument("--target", type=int, required=True)
  parser.add_argument("--factor-bits", type=int, required=True)
  parser.add_argument("--coefficient-bound", type=int, required=True)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--master-time-limit", type=float, default=300.0)
  parser.add_argument("--oracle-time-limit", type=float, default=300.0)
  parser.add_argument("--maximum-iterations", type=int, default=256)
  parser.add_argument("--seed", type=int, default=1)
  parser.add_argument("--feasibility-only", action="store_true")
  parser.add_argument("--oracle-batch-size", type=int, default=256)
  parser.add_argument(
    "--continuous-support-limit", type=int,
    help=(
      "select at most this many filter features with a continuous L1 graph "
      "solve before the exact integer/global search"
    ),
  )
  parser.add_argument("--band-zero-oracle", action="store_true")
  parser.add_argument("--separable-filter", action="store_true")
  parser.add_argument("--continuous-variable-closure", action="store_true")
  parser.add_argument(
    "--all-band-zero-limit", type=int,
    help=(
      "require the filter to vanish on every raw in-band operand pair, "
      "provided their count does not exceed this limit"
    ),
  )
  parser.add_argument(
    "--resume", type=Path,
    help="reuse global counterexample cuts from an earlier checkpoint",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  initial_cuts = ()
  if args.resume is not None:
    source = json.loads(args.resume.read_text(encoding="utf-8"))
    initial_cuts = tuple(source.get("global_cut_words", ()))
  payload = search_range_filter(
    args.exponent,
    args.target,
    args.factor_bits,
    args.coefficient_bound,
    threads=args.threads,
    master_time_limit=args.master_time_limit,
    oracle_time_limit=args.oracle_time_limit,
    maximum_iterations=args.maximum_iterations,
    seed=args.seed,
    initial_cuts=initial_cuts,
    minimize_l1=not args.feasibility_only,
    oracle_batch_size=args.oracle_batch_size,
    continuous_support_limit=args.continuous_support_limit,
    continuous_variable_closure=args.continuous_variable_closure,
    all_band_zero_limit=args.all_band_zero_limit,
    band_zero_oracle=args.band_zero_oracle,
    separable_filter=args.separable_filter,
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload.get(key) for key in (
      "exponent", "target", "factor_bits", "mobius_variables",
      "inverse_graph_rows", "factor_graph_rows", "coefficient_bound",
      "status", "iterations", "global_cuts", "oracle_minimum",
      "runtime_seconds", "filter_max_abs_coefficient", "filter_nonzeros",
      "combined_linear_nonzeros", "combined_quadratic_nonzeros",
      "combined_maximum_degree", "combined_max_abs_qubo_coefficient",
      "combined_max_abs_four_times_ising_h",
      "combined_max_abs_four_times_ising_j",
    )
  }))


if __name__ == "__main__":
  main()
