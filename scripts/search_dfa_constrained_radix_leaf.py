#!/usr/bin/env python3
"""Search fixed-radix modular leaves over exhaustively enumerated DFA languages."""

from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.generate_qubo_mod_maxq2_cache import DEFAULT_OUTPUT as MAXQ2_CACHE
from scripts.scan_modular_basis_pair_catalog import (
  normalize_integer_coefficients,
  qubo_features,
  rationalize,
)


def enumerate_dfa_languages(width: int, maximum_states: int):
  """Yield each distinct fixed-width language with a smallest DFA witness."""
  seen: set[int] = set()
  for states in range(1, maximum_states + 1):
    for transitions in itertools.product(range(states), repeat=2 * states):
      reachable = {0}
      changed = True
      while changed:
        changed = False
        for state in tuple(reachable):
          for symbol in (0, 1):
            target = transitions[2 * state + symbol]
            if target not in reachable:
              reachable.add(target)
              changed = True
      if len(reachable) != states:
        continue
      for accepting_bits in range(1, 1 << states):
        language = 0
        for word in range(1 << width):
          state = 0
          for position in range(width):
            symbol = (word >> position) & 1
            state = transitions[2 * state + symbol]
          if accepting_bits >> state & 1:
            language |= 1 << word
        if language in seen:
          continue
        seen.add(language)
        yield {
          "language": language,
          "states": states,
          "transitions": transitions,
          "accepting_states": tuple(
            state for state in range(states)
            if accepting_bits >> state & 1
          ),
        }


def accepted_words(language: int, width: int) -> tuple[int, ...]:
  return tuple(word for word in range(1 << width) if language >> word & 1)


def residues_for_words(
    words: tuple[int, ...], basis: tuple[int, ...], modulus: int,
) -> dict[int, tuple[int, ...]]:
  grouped = defaultdict(list)
  for word in words:
    residue = sum(
      weight * ((word >> bit) & 1) for bit, weight in enumerate(basis)
    ) % modulus
    grouped[residue].append(word)
  return {residue: tuple(values) for residue, values in grouped.items()}


def relation_rows(
    modulus: int,
    left_basis: tuple[int, ...],
    right_basis: tuple[int, ...],
    left_language: int,
    right_language: int,
):
  left_width, right_width = len(left_basis), len(right_basis)
  left_accepted = accepted_words(left_language, left_width)
  right_accepted = accepted_words(right_language, right_width)
  left_by_residue = residues_for_words(left_accepted, left_basis, modulus)
  right_by_residue = residues_for_words(right_accepted, right_basis, modulus)
  units = tuple(residue for residue in range(modulus)
                if math.gcd(residue, modulus) == 1)
  if any(unit not in left_by_residue for unit in units):
    return None
  if any(unit not in right_by_residue for unit in units):
    return None
  legal_rows = []
  groups = []
  for left_word in left_accepted:
    for right_word in right_accepted:
      legal_rows.append(left_word | (right_word << left_width))
  for unit in units:
    inverse = pow(unit, -1, modulus)
    groups.append(np.asarray([
      left_word | (right_word << left_width)
      for left_word in left_by_residue[unit]
      for right_word in right_by_residue[inverse]
    ], dtype=np.int64))
  valid_rows = np.concatenate(groups)
  return (
    np.asarray(sorted(set(legal_rows) - set(map(int, valid_rows))),
               dtype=np.int64),
    groups,
    left_by_residue,
    right_by_residue,
  )


def verify_shared_leaf(
    features: np.ndarray,
    positive_rows: np.ndarray,
    groups: list[np.ndarray],
    coefficients,
) -> bool:
  coefficients = np.asarray(tuple(coefficients), dtype=np.int64)
  energies = features @ coefficients
  return bool(
    np.all(energies >= 0)
    and np.all(energies[positive_rows] >= 1)
    and all(
      np.any(energies[np.asarray(group, dtype=np.int64)] == 0)
      for group in groups
    )
  )


def solve_shared_leaf(
    env,
    features: np.ndarray,
    positive_rows: np.ndarray,
    groups: list[np.ndarray],
    relaxation_timeout: float,
    integer_timeout: float,
    seed: int,
    coefficient_bound: int = 2,
    coefficient_start=None,
):
  import gurobipy as gp
  from gurobipy import GRB

  feature_count = features.shape[1]
  singleton_rows = np.asarray(
    [int(group[0]) for group in groups if len(group) == 1], dtype=np.int64
  )
  ambiguous = [group for group in groups if len(group) > 1]
  started = time.monotonic()

  def build(integer: bool, timeout: float):
    model = gp.Model(env=env)
    model.Params.OutputFlag = 0
    model.Params.Presolve = 2
    model.Params.Threads = 1
    model.Params.Seed = seed
    model.Params.TimeLimit = timeout
    if integer:
      model.Params.MIPFocus = 1
      model.Params.IntegralityFocus = 1
      model.Params.SolutionLimit = 1
    q = model.addMVar(
      feature_count, lb=-coefficient_bound, ub=coefficient_bound,
      vtype=GRB.INTEGER if integer else GRB.CONTINUOUS, name="q",
    )
    if integer and coefficient_start is not None:
      start = np.zeros(feature_count, dtype=np.float64)
      for index, value in dict(coefficient_start).items():
        if not 0 <= int(index) < feature_count:
          raise ValueError("coefficient start index is out of range")
        start[int(index)] = max(
          -coefficient_bound, min(coefficient_bound, float(value))
        )
      q.Start = start
    model.addMConstr(
      features, q, GRB.GREATER_EQUAL,
      np.zeros(features.shape[0], dtype=np.float64),
    )
    if len(positive_rows):
      model.addMConstr(
        features[positive_rows], q, GRB.GREATER_EQUAL,
        np.ones(len(positive_rows), dtype=np.float64),
      )
    if len(singleton_rows):
      model.addMConstr(
        features[singleton_rows], q, GRB.EQUAL,
        np.zeros(len(singleton_rows), dtype=np.float64),
      )
    if integer:
      for group_index, group in enumerate(ambiguous):
        group = np.asarray(group, dtype=np.int64)
        selectors = model.addMVar(
          len(group), vtype=GRB.BINARY,
          name=f"representative_{group_index}",
        )
        bounds = (
          np.count_nonzero(features[group], axis=1) * coefficient_bound
        ).astype(np.float64)
        model.addConstr(features[group] @ q + bounds * selectors <= bounds)
        model.addConstr(selectors.sum() == 1)
    else:
      for group in ambiguous:
        group = np.asarray(group, dtype=np.int64)
        bounds = (
          np.count_nonzero(features[group], axis=1) * coefficient_bound
        ).astype(np.float64)
        model.addConstr((features[group] / bounds[:, None] @ q).sum()
                        <= len(group) - 1)
    model.setObjective(0.0, GRB.MINIMIZE)
    return model, q

  for integer, timeout in ((False, relaxation_timeout), (True, integer_timeout)):
    model, q = build(integer, timeout)
    try:
      model.optimize()
      if model.Status == GRB.INFEASIBLE:
        return (
          "bounded_unsat" if integer else "relaxation_unsat",
          None, time.monotonic() - started,
        )
      if not model.SolCount:
        if not integer:
          continue
        return "timeout", None, time.monotonic() - started
      raw = np.asarray(q.X)
      candidate = (
        normalize_integer_coefficients(np.rint(raw).astype(int))
        if integer else rationalize(raw)
      )
      if candidate is not None and max(
          map(abs, candidate), default=0
      ) <= coefficient_bound and verify_shared_leaf(
          features, positive_rows, groups, candidate
      ):
        return "sat", tuple(map(int, candidate)), time.monotonic() - started
      if not integer and integer_timeout <= 0:
        return "relaxation_survivor", None, time.monotonic() - started
      if integer:
        return "unknown", None, time.monotonic() - started
    finally:
      model.dispose()
  return "timeout", None, time.monotonic() - started


def cache_entry(modulus: int, path: Path):
  entries = load_modular_cache(path)
  return entries.get((modulus, 1, False))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--states", type=int, default=2)
  parser.add_argument("--cache", type=Path)
  parser.add_argument(
    "--mode", choices=("calibrate", "search"), default="calibrate"
  )
  parser.add_argument(
    "--language-pairs", choices=("same", "cartesian"), default="same"
  )
  parser.add_argument("--relaxation-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=5.0)
  parser.add_argument("--maximum-candidates", type=int, default=0)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  cache = args.cache or (
    MAXQ2_CACHE if args.mode == "calibrate" else DEFAULT_MODULAR_CACHE
  )
  entry = cache_entry(args.modulus, cache)
  if entry is None:
    raise ValueError("requested cache entry is missing")
  left_basis = tuple(map(int, entry[2]))
  right_basis = tuple(map(int, entry[3]))
  if len(left_basis) != len(right_basis):
    raise ValueError("first generic DFA experiment expects equal side widths")
  width = len(left_basis)
  total_width = 2 * width
  rows = np.arange(1 << total_width, dtype=np.uint64)
  shifts = np.arange(total_width, dtype=np.uint64)
  bits = ((rows[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  languages = list(enumerate_dfa_languages(width, args.states))
  left_languages = []
  right_languages = []
  units = set(range(1, args.modulus))
  for dfa in languages:
    words = accepted_words(int(dfa["language"]), width)
    if units <= set(residues_for_words(words, left_basis, args.modulus)):
      left_languages.append(dfa)
    if units <= set(residues_for_words(words, right_basis, args.modulus)):
      right_languages.append(dfa)
  language_pairs = (
    ((dfa, dfa) for dfa in languages)
    if args.language_pairs == "same"
    else itertools.product(left_languages, right_languages)
  )
  candidates = []
  for left_dfa, right_dfa in language_pairs:
    relation = relation_rows(
      args.modulus, left_basis, right_basis,
      int(left_dfa["language"]), int(right_dfa["language"]),
    )
    if relation is None:
      continue
    positive_rows, groups, left_by_residue, right_by_residue = relation
    left_count = len(accepted_words(int(left_dfa["language"]), width))
    right_count = len(accepted_words(int(right_dfa["language"]), width))
    candidates.append((
      left_count + right_count,
      max(int(left_dfa["states"]), int(right_dfa["states"])),
      int(left_dfa["language"]), int(right_dfa["language"]),
      left_dfa, right_dfa, left_count, right_count,
      positive_rows, groups, left_by_residue, right_by_residue,
    ))
  candidates.sort(key=lambda item: item[:4])
  if args.maximum_candidates:
    candidates = candidates[:args.maximum_candidates]

  records = []
  if args.mode == "calibrate":
    coefficients = tuple(map(int, entry[6]))
    for (_total_count, states, left_language, right_language,
         left_dfa, right_dfa, left_count, right_count,
         positive_rows, groups, left_map, right_map) in candidates:
      if not verify_shared_leaf(features, positive_rows, groups, coefficients):
        continue
      records.append({
        "status": "sat-existing-certificate",
        "left_accepted_words": left_count,
        "right_accepted_words": right_count,
        "states": states,
        "left_language": left_language,
        "right_language": right_language,
        "left_transitions": list(left_dfa["transitions"]),
        "right_transitions": list(right_dfa["transitions"]),
        "left_accepting_states": list(left_dfa["accepting_states"]),
        "right_accepting_states": list(right_dfa["accepting_states"]),
        "left_multiplicities": {str(k): len(v) for k, v in left_map.items()},
        "right_multiplicities": {str(k): len(v) for k, v in right_map.items()},
      })
      break
  else:
    import gurobipy as gp
    env = gp.Env(empty=True)
    env.setParam("OutputFlag", 0)
    env.start()
    try:
      for index, (_total_count, states, left_language, right_language,
                  left_dfa, right_dfa, left_count, right_count,
                  positive_rows, groups, left_map, right_map) in enumerate(candidates):
        status, coefficients, seconds = solve_shared_leaf(
          env, features, positive_rows, groups,
          args.relaxation_timeout, args.integer_timeout,
          args.seed + index,
        )
        record = {
          "candidate_index": index, "status": status,
          "seconds": seconds,
          "left_accepted_words": left_count,
          "right_accepted_words": right_count,
          "states": states,
          "left_language": left_language,
          "right_language": right_language,
          "left_transitions": list(left_dfa["transitions"]),
          "right_transitions": list(right_dfa["transitions"]),
          "left_accepting_states": list(left_dfa["accepting_states"]),
          "right_accepting_states": list(right_dfa["accepting_states"]),
          "coefficients": list(coefficients or ()),
        }
        records.append(record)
        print(json.dumps(record, separators=(",", ":")), flush=True)
        if status == "sat":
          break
    finally:
      env.dispose()
  payload = {
    "format": "cryptoqubo.dfa-constrained-radix-leaf.v1",
    "modulus": args.modulus, "target": 1, "mode": args.mode,
    "cache": str(cache), "left_basis": list(left_basis),
    "right_basis": list(right_basis), "width": width,
    "maximum_states": args.states,
    "language_pairs": args.language_pairs,
    "distinct_languages": len(languages),
    "left_covering_languages": len(left_languages),
    "right_covering_languages": len(right_languages),
    "covering_candidate_languages": len(candidates),
    "records": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "modulus": args.modulus, "mode": args.mode,
    "distinct_languages": len(languages),
    "covering_candidates": len(candidates),
    "result": records[-1]["status"] if records else "none",
  }, indent=2))


if __name__ == "__main__":
  main()
