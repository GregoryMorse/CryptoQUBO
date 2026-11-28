#!/usr/bin/env python3
"""Jointly choose unit-equivalent leaf radices to balance CRT interfaces."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import sat_qubo.factoring_qubo as factoring_qubo
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.generate_qubo_mod_cache import cache_entry
from scripts.probe_compact_crt_assembly import (
  DEFAULT_CASES,
  DEFAULT_OVERLAY,
  _assembled_metrics,
  _catalog_overlay,
  _integer,
  _grouped_input_assembly,
  _term_class,
  probe_case,
)


def _scaled_entry(entry: tuple, modulus: int, unit: int) -> tuple:
  inverse = pow(unit, -1, modulus)
  left = tuple(unit * int(weight) % modulus or modulus for weight in entry[2])
  right = tuple(
    inverse * int(weight) % modulus or modulus for weight in entry[3]
  )
  return (
    entry[0], entry[1], left, right,
    entry[4], entry[5], entry[6], entry[7],
  )


def _catalog_candidate_entries(
    path: Path, *, coefficient_bound: int = 2,
) -> dict[int, list[tuple]]:
  """Load every verified target-one product leaf, not only the cache winner."""
  grouped: dict[int, list[tuple]] = {}
  seen = set()
  for line_number, line in enumerate(
      path.read_text(encoding="utf-8").splitlines(), start=1
  ):
    if not line.strip():
      continue
    record = json.loads(line)
    if (
        record.get("status", "sat") != "sat"
        or record.get("mode") != "product"
        or int(record.get("target", -1)) != 1
        or int(record.get("max_abs_coefficient", coefficient_bound + 1))
        > coefficient_bound
        or not record.get("coefficients")
    ):
      continue
    modulus = int(record["modulus"])
    left_basis = tuple(map(int, record["left_basis"]))
    right_basis = tuple(map(int, record["right_basis"]))
    coefficients = tuple(map(int, record["coefficients"]))
    identity = (modulus, left_basis, right_basis, coefficients)
    if identity in seen:
      continue
    seen.add(identity)
    problem = ExistentialModularMultiplicationProblem(
      modulus, 1, left_basis, right_basis
    )
    zero_witnesses = []
    for original in itertools.product((0, 1), repeat=problem.n):
      if qubo_energy(coefficients, original, ()) == 0:
        zero_witnesses.append((problem.residues(original), original, ()))
    if not zero_witnesses:
      raise ValueError(f"catalog record {path}:{line_number} has no zeros")
    grouped.setdefault(modulus, []).append(
      cache_entry(problem, coefficients, zero_witnesses)
    )
  return grouped


@contextmanager
def _temporary_entries(entries: dict):
  soldict = factoring_qubo.get_qubo_ilp_mul_mod_n_eq_k_sols()
  previous = {key: soldict[key] for key in entries}
  soldict.update(entries)
  factoring_qubo._compact_modular_auxiliary_count.cache_clear()
  factoring_qubo.get_crt_modulus_cost.cache_clear()
  try:
    yield
  finally:
    soldict.update(previous)
    factoring_qubo._compact_modular_auxiliary_count.cache_clear()
    factoring_qubo.get_crt_modulus_cost.cache_clear()


def _build_blocks(bits: int, target: int, moduli, entries: dict) -> tuple:
  first = [item[0] for item in factoring_qubo.var_to_bits("p", bits)]
  second = [item[0] for item in factoring_qubo.var_to_bits("q", bits)]
  inputs = tuple(first + second)
  weights = [1 << bit for bit in range(bits)]
  bqm, constant, submap, subidx = {}, 0, {}, 0
  deltas = []
  with _temporary_entries(entries):
    for modulus in moduli:
      before = dict(bqm)
      bqm, constant, submap, subidx = (
        factoring_qubo._add_crt_modular_constraints(
          [(modulus, None)], first, second, target,
          weights, weights, bqm, constant, submap, subidx,
        )
      )
      delta = {
        term: bqm.get(term, 0) - before.get(term, 0)
        for term in set(before) | set(bqm)
        if bqm.get(term, 0) - before.get(term, 0)
      }
      deltas.append((modulus, delta))
  return bqm, constant, inputs, tuple(deltas)


def _candidate(bits: int, target: int, modulus: int, unit: int, entry: tuple) -> dict:
  key = (modulus, 1, False)
  bqm, constant, inputs, _deltas = _build_blocks(
    bits, target, (modulus,), {key: entry}
  )
  input_set = set(inputs)
  interface = {
    term: _integer(value)
    for term, value in bqm.items()
    if value and all(variable in input_set for variable in term)
  }
  internal = [
    abs(_integer(value)) for term, value in bqm.items()
    if value and not all(variable in input_set for variable in term)
  ]
  return {
    "modulus": modulus,
    "unit": unit,
    "entry": entry,
    "interface": interface,
    "internal_maxQ": max(internal, default=0),
    "block_maxQ": max(
      max(map(abs, interface.values()), default=0), max(internal, default=0)
    ),
    "constant": _integer(constant),
  }


def _solve(candidates_by_modulus: dict) -> tuple[dict, int]:
  candidates = [
    candidate
    for modulus in candidates_by_modulus
    for candidate in candidates_by_modulus[modulus]
  ]
  terms = sorted({
    term for candidate in candidates for term in candidate["interface"]
  })
  t_index = len(candidates)
  rows, columns, values, lower, upper = [], [], [], [], []

  def add(entries, lb, ub):
    row = len(lower)
    for column, value in entries:
      rows.append(row)
      columns.append(column)
      values.append(value)
    lower.append(lb)
    upper.append(ub)

  offset = 0
  for modulus, choices in candidates_by_modulus.items():
    add(((offset + index, 1) for index in range(len(choices))), 1, 1)
    offset += len(choices)
  for term in terms:
    expression = [
      (index, candidate["interface"].get(term, 0))
      for index, candidate in enumerate(candidates)
      if candidate["interface"].get(term, 0)
    ]
    add((*expression, (t_index, -1)), -np.inf, 0)
    add((*((index, -value) for index, value in expression),
         (t_index, -1)), -np.inf, 0)
  for index, candidate in enumerate(candidates):
    add(((index, candidate["internal_maxQ"]), (t_index, -1)), -np.inf, 0)

  matrix = coo_array(
    (values, (rows, columns)), shape=(len(lower), len(candidates) + 1)
  ).tocsr()
  objective = np.zeros(len(candidates) + 1)
  objective[t_index] = 1
  result = milp(
    objective,
    integrality=np.asarray([1] * len(candidates) + [0]),
    bounds=Bounds(
      np.asarray([0] * len(candidates) + [0]),
      np.asarray([1] * len(candidates) + [np.inf]),
    ),
    constraints=LinearConstraint(matrix, np.asarray(lower), np.asarray(upper)),
    options={"time_limit": 60},
  )
  if not result.success or result.x is None:
    raise RuntimeError(f"unit-gauge MILP failed: {result.message}")
  selected = {}
  offset = 0
  for modulus, choices in candidates_by_modulus.items():
    index = max(range(len(choices)), key=lambda item: result.x[offset + item])
    selected[modulus] = choices[index]
    offset += len(choices)
  return selected, int(round(result.x[t_index]))


def _interface_distinct_candidates(candidates_by_modulus: dict) -> dict:
  """Remove choices indistinguishable to the max-coefficient assembly MILP."""
  reduced = {}
  for modulus, choices in candidates_by_modulus.items():
    representatives = {}
    for candidate in choices:
      signature = (
        tuple(sorted(candidate["interface"].items(), key=str)),
        candidate["internal_maxQ"],
      )
      representatives.setdefault(signature, candidate)
    reduced[modulus] = list(representatives.values())
  return reduced


def _solve_grouped(candidates_by_modulus: dict, group_count: int) -> tuple:
  """Jointly select leaf/gauge candidates and their scalar-sharing groups."""
  candidates_by_modulus = _interface_distinct_candidates(
    candidates_by_modulus
  )
  moduli = tuple(candidates_by_modulus)
  group_count = int(group_count)
  if not 1 <= group_count <= len(moduli):
    raise ValueError("group count must lie between one and the modulus count")

  indexed = []
  by_modulus = {modulus: [] for modulus in moduli}
  by_group = [[] for _ in range(group_count)]
  for modulus in moduli:
    for choice_index, candidate in enumerate(candidates_by_modulus[modulus]):
      for group in range(group_count):
        index = len(indexed)
        indexed.append((modulus, choice_index, group, candidate))
        by_modulus[modulus].append(index)
        by_group[group].append(index)
  t_index = len(indexed)
  rows, columns, values, lower, upper = [], [], [], [], []

  def add(entries, lb, ub):
    row = len(lower)
    for column, value in entries:
      rows.append(row)
      columns.append(column)
      values.append(value)
    lower.append(lb)
    upper.append(ub)

  for modulus in moduli:
    add(((index, 1) for index in by_modulus[modulus]), 1, 1)
  for group in range(group_count):
    add(((index, 1) for index in by_group[group]), 1, np.inf)

  equality_degrees = [0] * group_count
  for child in range(1, group_count):
    parent = (child - 1) // 2
    equality_degrees[parent] += 1
    equality_degrees[child] += 1
  terms = sorted({
    term
    for _modulus, _choice, _group, candidate in indexed
    for term in candidate["interface"]
  }, key=str)
  for group in range(group_count):
    for term in terms:
      expression = [
        (index, candidate["interface"].get(term, 0))
        for index, (_modulus, _choice, assigned, candidate)
        in enumerate(indexed)
        if assigned == group and candidate["interface"].get(term, 0)
      ]
      equality_bias = equality_degrees[group] if term[0] == term[1] else 0
      add((*expression, (t_index, -1)), -np.inf, -equality_bias)
      add((*((index, -value) for index, value in expression),
           (t_index, -1)), -np.inf, equality_bias)
  for index, (_modulus, _choice, _group, candidate) in enumerate(indexed):
    add(((index, candidate["internal_maxQ"]), (t_index, -1)), -np.inf, 0)

  matrix = coo_array(
    (values, (rows, columns)), shape=(len(lower), len(indexed) + 1)
  ).tocsr()
  objective = np.zeros(len(indexed) + 1)
  objective[t_index] = 1
  result = milp(
    objective,
    integrality=np.asarray([1] * len(indexed) + [0]),
    bounds=Bounds(
      np.asarray([0] * len(indexed) + [2 if group_count > 1 else 0]),
      np.asarray([1] * len(indexed) + [np.inf]),
    ),
    constraints=LinearConstraint(matrix, np.asarray(lower), np.asarray(upper)),
    options={"time_limit": 60},
  )
  if result.x is None:
    raise RuntimeError(f"grouped adapter MILP failed: {result.message}")
  selected = {}
  assignments = {}
  for modulus in moduli:
    index = max(by_modulus[modulus], key=lambda item: result.x[item])
    _modulus, _choice, group, candidate = indexed[index]
    selected[modulus] = candidate
    assignments[modulus] = group
  return selected, assignments, int(math.ceil(result.x[t_index] - 1e-7)), {
    "status": int(result.status),
    "message": result.message,
    "interface_distinct_candidate_counts": {
      str(modulus): len(candidates_by_modulus[modulus]) for modulus in moduli
    },
  }


def _candidate_pool(bits: int, target: int, moduli, candidate_entries=None):
  soldict = factoring_qubo.get_qubo_ilp_mul_mod_n_eq_k_sols()
  candidates_by_modulus = {}
  for modulus in moduli:
    bases = (
      candidate_entries.get(modulus, ()) if candidate_entries is not None
      else ()
    )
    if not bases:
      bases = (soldict[(modulus, 1, False)],)
    choices = []
    seen = set()
    for base_index, base in enumerate(bases):
      if int(base[0]) > bits or int(base[1]) > bits:
        continue
      for unit in range(1, modulus):
        if math.gcd(unit, modulus) != 1:
          continue
        scaled = _scaled_entry(base, modulus, unit)
        identity = (
          scaled[0], scaled[1], scaled[2], scaled[3],
          tuple(scaled[6]), tuple(map(frozenset, scaled[7])),
        )
        if identity in seen:
          continue
        seen.add(identity)
        candidate = _candidate(bits, target, modulus, unit, scaled)
        candidate["base_index"] = base_index
        choices.append(candidate)
    if not choices:
      raise ValueError(f"no catalog candidate for modulus {modulus}")
    candidates_by_modulus[modulus] = choices
  return candidates_by_modulus


def optimize_case(
    bits: int, target: int, moduli, *, candidate_entries=None,
) -> dict:
  candidates_by_modulus = _candidate_pool(
    bits, target, moduli, candidate_entries
  )
  selected, predicted = _solve(candidates_by_modulus)
  entries = {
    (modulus, 1, False): candidate["entry"]
    for modulus, candidate in selected.items()
  }
  bqm, constant, inputs, _deltas = _build_blocks(bits, target, moduli, entries)
  baseline = probe_case(bits, target, moduli, scan_partitions=False)
  optimized = _assembled_metrics(bqm, constant, inputs)
  return {
    "operand_bits": bits,
    "target": target,
    "moduli": list(moduli),
    "baseline_maxQ": baseline["assembled"]["max_abs_coefficient"],
    "optimized_maxQ": optimized["max_abs_coefficient"],
    "predicted_maxQ": predicted,
    "variables": optimized["variables"],
    "quadratic_terms": optimized["quadratic_terms"],
    "selected_units": {
      str(modulus): selected[modulus]["unit"] for modulus in moduli
    },
    "candidate_counts": {
      str(modulus): len(candidates_by_modulus[modulus]) for modulus in moduli
    },
    "selected_base_indices": {
      str(modulus): selected[modulus]["base_index"] for modulus in moduli
    },
    "selected_left_bases": {
      str(modulus): list(selected[modulus]["entry"][2])
      for modulus in moduli
    },
    "selected_right_bases": {
      str(modulus): list(selected[modulus]["entry"][3])
      for modulus in moduli
    },
    "selected_block_maxQ": {
      str(modulus): selected[modulus]["block_maxQ"] for modulus in moduli
    },
  }


def optimize_grouped_case(
    bits: int, target: int, moduli, group_count: int, *, candidate_entries=None,
) -> dict:
  """Optimize radix, unit gauge, and scalar-sharing partition jointly."""
  moduli = tuple(map(int, moduli))
  candidates_by_modulus = _candidate_pool(
    bits, target, moduli, candidate_entries
  )
  selected, assignments, predicted, solve_metrics = _solve_grouped(
    candidates_by_modulus, group_count
  )
  entries = {
    (modulus, 1, False): candidate["entry"]
    for modulus, candidate in selected.items()
  }
  _shared, constant, inputs, deltas = _build_blocks(
    bits, target, moduli, entries
  )
  assignment = tuple(assignments[modulus] for modulus in moduli)
  grouped = _grouped_input_assembly(
    deltas,
    inputs,
    group_size=max(assignment.count(group) for group in range(group_count)),
    topology="balanced",
    group_assignment=assignment,
  )
  grouped_bqm = grouped.pop("bqm")
  optimized = _assembled_metrics(grouped_bqm, constant, inputs)
  if optimized["max_abs_coefficient"] != predicted:
    raise AssertionError(
      f"grouped MILP predicted maxQ {predicted}, built {optimized['max_abs_coefficient']}"
    )
  return {
    "operand_bits": bits,
    "target": target,
    "moduli": list(moduli),
    "groups": group_count,
    "partition": [
      [modulus for modulus in moduli if assignments[modulus] == group]
      for group in range(group_count)
    ],
    "optimized_maxQ": optimized["max_abs_coefficient"],
    "predicted_maxQ": predicted,
    "variables": optimized["variables"],
    "quadratic_terms": optimized["quadratic_terms"],
    "replica_variables": grouped["replica_variables"],
    "selected_units": {
      str(modulus): selected[modulus]["unit"] for modulus in moduli
    },
    "selected_left_bases": {
      str(modulus): list(selected[modulus]["entry"][2])
      for modulus in moduli
    },
    "selected_right_bases": {
      str(modulus): list(selected[modulus]["entry"][3])
      for modulus in moduli
    },
    **solve_metrics,
  }
def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  parser.add_argument("--catalog-overlay", type=Path, default=DEFAULT_OVERLAY)
  parser.add_argument(
    "--all-catalog-candidates", action="store_true",
    help="jointly optimize every verified max-Q<=2 leaf and its unit orbit",
  )
  parser.add_argument(
    "--joint-grouped", action="store_true",
    help="also optimize scalar-sharing group assignment with leaf and gauge",
  )
  args = parser.parse_args()
  with _catalog_overlay(args.catalog_overlay):
    candidate_entries = (
      _catalog_candidate_entries(args.catalog_overlay)
      if args.all_catalog_candidates else None
    )
    if args.joint_grouped:
      cases = [
        {
          "operand_bits": case[0],
          "target": case[1],
          "moduli": list(case[2]),
          "group_curve": [
            optimize_grouped_case(
              *case, groups, candidate_entries=candidate_entries
            )
            for groups in range(1, len(case[2]) + 1)
          ],
        }
        for case in DEFAULT_CASES
      ]
    else:
      cases = [
        optimize_case(*case, candidate_entries=candidate_entries)
        for case in DEFAULT_CASES
      ]
  payload = {
    "format": "cryptoqubo.crt-adapter-unit-gauge.v3",
    "all_catalog_candidates": args.all_catalog_candidates,
    "joint_grouped": args.joint_grouped,
    "cases": cases,
  }
  args.json.parent.mkdir(parents=True, exist_ok=True)
  args.json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  rows = ["# CRT adapter unit-gauge optimization"]
  for case in cases:
    if args.joint_grouped:
      rows.append(
        f"bits={case['operand_bits']} moduli={len(case['moduli'])} "
        "curve=" + ",".join(
          f"{row['groups']}:{row['variables']}/{row['optimized_maxQ']}"
          for row in case["group_curve"]
        )
      )
    else:
      rows.append(
        f"bits={case['operand_bits']} moduli={len(case['moduli'])} "
        f"baseline_maxQ={case['baseline_maxQ']} "
        f"optimized_maxQ={case['optimized_maxQ']} "
        f"candidates={case['candidate_counts']} "
        f"units={case['selected_units']}"
      )
  text = "\n".join(rows) + "\n"
  args.text.write_text(text, encoding="utf-8")
  print(text, end="")


if __name__ == "__main__":
  main()
