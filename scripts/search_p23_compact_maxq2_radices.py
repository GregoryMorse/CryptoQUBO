#!/usr/bin/env python3
"""Checkpointed compact p=23 max-Q=2 hunt over expanded radix codebooks.

This is the constructive counterpart to the semantic-forest diagnostics.
Radix codebooks are generated cheaply from the complete width-five class
catalog, with one or two added coordinates.  The exact grouped-integer
separator then chooses at least one zero representative for every inverse
semantic.  The emitted formula is aux-free; added coordinates are radix
variables, not zero-weight auxiliary state.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import itertools
import sys
import time
from typing import Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.rank_maxq2_zero_sum_radices import (
  enumerate_radix_classes,
  rank_bases,
  verified_training_pairs,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)
from scripts.generate_qubo_mod_maxq2_cache import unit_residues


MODULUS = 23
DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament" / "compact_radix_hunt"
)


def canonical_oriented_pair(
    left: Sequence[int], right: Sequence[int], modulus: int = MODULUS,
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  """Quotient paired scaling, and side swap only at equal widths."""
  candidates = []
  for unit in unit_residues(modulus):
    inverse = pow(unit, -1, modulus)
    first = tuple(sorted(unit * int(value) % modulus for value in left))
    second = tuple(sorted(inverse * int(value) % modulus for value in right))
    candidates.append((first, second))
    if len(first) == len(second):
      candidates.append((second, first))
  return min(candidates)


def pair_identity(left: Sequence[int], right: Sequence[int]) -> str:
  payload = json.dumps(canonical_oriented_pair(left, right), separators=(",", ":"))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:24]


def training_ranking() -> list[tuple[int, ...]]:
  training, rejected = verified_training_pairs()
  if rejected:
    raise RuntimeError(f"bad training certificates: {rejected}")
  templates = sorted({
    (int(row["modulus"]), tuple(row[side]))
    for row in training for side in ("left_basis", "right_basis")
  })
  return [
    tuple(row["basis"])
    for row in rank_bases(
      enumerate_radix_classes(MODULUS, 5), MODULUS, templates
    )
  ]


def production_anchor() -> tuple[tuple[int, ...], tuple[int, ...]]:
  payload = json.loads(
    (ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k.json").read_text(
      encoding="utf-8"
    )
  )
  for row in payload.get("entries", ()):
    if (
        int(row.get("modulus", -1)) == MODULUS
        and row.get("relation") == "fixed_product"
        and int(row.get("target", -1)) == 1
    ):
      coefficients = tuple(map(int, row["coefficients"]))
      if max(map(abs, coefficients), default=0) <= 4:
        return tuple(map(int, row["left_basis"])), tuple(map(int, row["right_basis"]))
  raise RuntimeError("verified p=23 production anchor was not found")


def production_anchor_zero_rows(
    left_width: int, right_width: int,
) -> tuple[int, ...]:
  payload = json.loads(
    (ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k.json").read_text(
      encoding="utf-8"
    )
  )
  for row in payload.get("entries", ()):
    if (
        int(row.get("modulus", -1)) == MODULUS
        and row.get("relation") == "fixed_product"
        and int(row.get("target", -1)) == 1
        and len(row.get("left_basis", ())) == 5
        and len(row.get("right_basis", ())) == 5
    ):
      # Added high bits are zero, so the old raw words embed canonically.
      left_count = 1 << left_width
      return tuple(
        int(left_word) + int(right_word) * left_count
        for left_word, right_word, _auxiliary in row["zero_minterms"]
      )
  raise RuntimeError("verified p=23 anchor zero rows were not found")


def anchored_expansions(
    left_width: int, right_width: int,
) -> Sequence[tuple[tuple[int, ...], tuple[int, ...]]]:
  left, right = production_anchor()
  left_extra = left_width - len(left)
  right_extra = right_width - len(right)
  if min(left_extra, right_extra) < 0:
    return ()
  residues = tuple(range(1, MODULUS))
  left_additions = itertools.combinations_with_replacement(residues, left_extra)
  # Materialize the much smaller left side so the nested product is reusable.
  left_additions = tuple(left_additions)
  result = []
  for left_added in left_additions:
    for right_added in itertools.combinations_with_replacement(residues, right_extra):
      result.append((
        tuple(sorted((*left, *left_added))),
        tuple(sorted((*right, *right_added))),
      ))
  # Duplicating an existing weight is the most direct coefficient-splitting
  # hypothesis, so prioritize it before arbitrary new weights.
  def priority(pair):
    new_left = pair[0][len(left):] if False else ()
    score = sum(value in left for value in pair[0]) + sum(value in right for value in pair[1])
    return (-score, pair)
  return tuple(sorted(result, key=priority))


def expand(base: Sequence[int], width: int, rng: random.Random) -> tuple[int, ...]:
  values = list(map(int, base))
  while len(values) < width:
    roll = rng.random()
    if roll < 0.55:
      # Repetition supplies exchangeable raw representatives, the pattern
      # observed in 40/43 lower-prime certificates.
      values.append(rng.choice(values))
    elif roll < 0.80:
      # Powers/doublings preserve much of the additive cube structure.
      values.append((2 * rng.choice(values)) % MODULUS or 1)
    else:
      values.append(rng.randrange(1, MODULUS))
  return tuple(sorted(values))


def candidates(
    left_width: int, right_width: int, seed: int,
    shard_count: int, shard_index: int,
):
  ranking = training_ranking()
  rng = random.Random(seed)
  units = tuple(sorted(unit_residues(MODULUS)))
  seen = set()
  counter = 0
  for left, right in anchored_expansions(left_width, right_width):
    left, right = canonical_oriented_pair(left, right)
    identity = pair_identity(left, right)
    if identity in seen:
      continue
    seen.add(identity)
    counter += 1
    if int(identity, 16) % shard_count != shard_index:
      continue
    yield {
      "identity": identity,
      "generation_index": counter,
      "left_basis": left,
      "right_basis": right,
      "generator": "p23-production-anchor-expansion",
    }
  while True:
    # Half exploitation of the transferable top band, half broad exploration.
    def choose_base():
      if rng.random() < 0.5:
        return ranking[rng.randrange(min(40, len(ranking)))]
      return rng.choice(ranking)
    left = expand(choose_base(), left_width, rng)
    right = expand(choose_base(), right_width, rng)
    phase = rng.choice(units)
    right = tuple(sorted(phase * value % MODULUS for value in right))
    left, right = canonical_oriented_pair(left, right)
    identity = pair_identity(left, right)
    if identity in seen:
      continue
    seen.add(identity)
    assigned = int(identity, 16) % shard_count
    counter += 1
    if assigned != shard_index:
      continue
    yield {
      "identity": identity,
      "generation_index": counter,
      "left_basis": left,
      "right_basis": right,
      "generator": "lower-prime-ranked-random-expansion",
    }


def make_features(width: int) -> tuple[np.ndarray, np.ndarray]:
  words = np.arange(1 << width, dtype=np.uint64)
  shifts = np.arange(width, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def semantic_word_choices(
    basis: Sequence[int], bits: np.ndarray,
) -> dict[int, tuple[int, ...]]:
  values = (bits @ np.asarray(basis, dtype=np.int64)) % MODULUS
  return {
    residue: tuple(map(int, np.flatnonzero(values == residue)))
    for residue in unit_residues(MODULUS)
  }


def solve_fixed_forest(
    env, features: np.ndarray, valid_rows: np.ndarray,
    representatives: Sequence[int], *, coefficient_bound: int,
    timeout: float, seed: int,
):
  """Synthesize bounded coefficients after fixing one semantic matching."""
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid_rows = np.flatnonzero(~valid_mask)
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = 1
  model.Params.Seed = seed
  model.Params.MIPFocus = 1
  model.Params.IntegralityFocus = 1
  model.Params.SolutionLimit = 1
  model.Params.TimeLimit = timeout
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound,
    vtype=GRB.INTEGER, name="q"
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[invalid_rows], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid_rows), dtype=np.float64),
  )
  representative_rows = np.asarray(tuple(map(int, representatives)), dtype=np.int64)
  model.addMConstr(
    features[representative_rows], q, GRB.EQUAL,
    np.zeros(len(representative_rows), dtype=np.float64),
  )
  model.setObjective(0.0, GRB.MINIMIZE)
  try:
    model.optimize()
    if model.SolCount:
      return "sat", [int(round(value)) for value in q.X], time.monotonic() - started
    if model.Status == GRB.INFEASIBLE:
      return "unsat", None, time.monotonic() - started
    return "timeout", None, time.monotonic() - started
  finally:
    model.dispose()


def projected_lp_energy(
    env, features: np.ndarray, valid_rows: np.ndarray,
    groups: Sequence[np.ndarray], *, coefficient_bound: int,
    timeout: float, seed: int,
) -> tuple[str, np.ndarray | None, float]:
  """Solve the selector-free projection and return its row-energy guide."""
  import gurobipy as gp
  from gurobipy import GRB
  started = time.monotonic()
  valid_mask = np.zeros(len(features), dtype=bool)
  valid_mask[valid_rows] = True
  invalid = np.flatnonzero(~valid_mask)
  model = gp.Model(env=env)
  model.Params.OutputFlag = 0
  model.Params.Presolve = 2
  model.Params.Threads = 1
  model.Params.Seed = seed
  model.Params.TimeLimit = timeout
  q = model.addMVar(
    features.shape[1], lb=-coefficient_bound, ub=coefficient_bound, name="q"
  )
  model.addMConstr(
    features[valid_rows], q, GRB.GREATER_EQUAL,
    np.zeros(len(valid_rows), dtype=np.float64),
  )
  model.addMConstr(
    features[invalid], q, GRB.GREATER_EQUAL,
    np.ones(len(invalid), dtype=np.float64),
  )
  for group in groups:
    bounds = (
      np.count_nonzero(features[group], axis=1).astype(np.float64)
      * coefficient_bound
    )
    model.addConstr((features[group] / bounds[:, None] @ q).sum() <= len(group) - 1)
  model.setObjective(features[valid_rows].sum(axis=0) @ q, GRB.MINIMIZE)
  try:
    model.optimize()
    if model.SolCount:
      raw = np.asarray(q.X, dtype=np.float64)
      return "survivor", features @ raw, time.monotonic() - started
    if model.Status == GRB.INFEASIBLE:
      return "unsat", None, time.monotonic() - started
    return "timeout", None, time.monotonic() - started
  finally:
    model.dispose()


def guided_representatives(
    features: np.ndarray, groups: Sequence[np.ndarray], energies: np.ndarray,
    trial: int, seed: int, coefficient_bound: int = 2,
) -> tuple[int, ...]:
  chosen = []
  for group_index, group in enumerate(groups):
    if trial == 0:
      bounds = np.count_nonzero(features[group], axis=1) * coefficient_bound
      score = energies[group] / bounds
    elif trial == 1:
      score = energies[group]
    else:
      rng = random.Random(seed + trial * 1000003 + group_index * 9176)
      jitter = np.asarray([rng.random() for _ in group])
      # Gradually widen from local tie-breaking to broad representative search.
      temperature = min(1.0, 0.02 * (trial - 1))
      scale = max(float(np.ptp(energies[group])), 1.0)
      score = energies[group] + temperature * scale * jitter
    chosen.append(int(group[int(np.argmin(score))]))
  return tuple(chosen)


def forest_representatives(
    left_basis: Sequence[int], right_basis: Sequence[int],
    left_bits: np.ndarray, right_bits: np.ndarray, rng: random.Random,
    trial: int,
) -> tuple[int, ...]:
  left = semantic_word_choices(left_basis, left_bits)
  right = semantic_word_choices(right_basis, right_bits)
  rows = []
  left_count = len(left_bits)
  for unit in sorted(unit_residues(MODULUS)):
    left_choices = left[unit]
    right_choices = right[pow(unit, -1, MODULUS)]
    if not left_choices or not right_choices:
      return ()
    if trial == 0:
      # Low-Hamming representatives reduce the number of active Q columns.
      left_word = min(left_choices, key=lambda word: (int(left_bits[word].sum()), word))
      right_word = min(right_choices, key=lambda word: (int(right_bits[word].sum()), word))
    elif trial == 1:
      left_word = max(left_choices, key=lambda word: (int(left_bits[word].sum()), -word))
      right_word = max(right_choices, key=lambda word: (int(right_bits[word].sum()), -word))
    else:
      left_word = rng.choice(left_choices)
      right_word = rng.choice(right_choices)
    rows.append(int(left_word) + int(right_word) * left_count)
  return tuple(rows)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--left-width", type=int, default=5)
  parser.add_argument("--right-width", type=int, default=6)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--max-pairs", type=int, default=0)
  parser.add_argument("--relaxation-timeout", type=float, default=0.5)
  parser.add_argument("--integer-timeout", type=float, default=3.0)
  parser.add_argument("--rounding-timeout", type=float, default=0.25)
  parser.add_argument("--rounding-trials", type=int, default=4)
  parser.add_argument("--forest-trials", type=int, default=12)
  parser.add_argument("--forest-timeout", type=float, default=0.75)
  parser.add_argument("--coefficient-bound", type=int, default=2)
  parser.add_argument("--guided-forest-trials", type=int, default=0)
  parser.add_argument("--guide-timeout", type=float, default=5.0)
  parser.add_argument(
    "--grouped-fallback", action="store_true",
    help="run the selector-free projected-LP representative guide",
  )
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  if min(args.left_width, args.right_width) < 5:
    parser.error("p=23 unit coverage requires at least five bits per side")
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard index")

  args.output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint = args.output_dir / "results.jsonl"
  existing = {}
  if checkpoint.exists():
    for line in checkpoint.read_text(encoding="utf-8").splitlines():
      if line.strip():
        row = json.loads(line)
        existing[row["identity"]] = row

  bits, features = make_features(args.left_width + args.right_width)
  left_bits = bits[:1 << args.left_width, :args.left_width]
  right_words = np.arange(1 << args.right_width, dtype=np.uint64)
  right_shifts = np.arange(args.right_width, dtype=np.uint64)
  right_bits = ((right_words[:, None] >> right_shifts[None, :]) & 1).astype(np.int8)
  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  processed = 0
  sat = None
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for row in candidates(
          args.left_width, args.right_width, args.seed,
          args.shard_count, args.shard_index):
        if row["identity"] in existing:
          continue
        if args.wall_time and time.monotonic() - started >= args.wall_time:
          break
        if args.max_pairs and processed >= args.max_pairs:
          break
        left = tuple(row["left_basis"])
        right = tuple(row["right_basis"])
        valid, groups = relation_rows(MODULUS, left, right, "product", 1, bits)
        status = "forest_unsat"
        coefficients = None
        rounds = 0
        seconds = 0.0
        forest_rng = random.Random(args.seed + int(row["generation_index"]))
        forest_statuses = Counter()
        if row.get("generator") == "p23-production-anchor-expansion":
          representatives = production_anchor_zero_rows(
            args.left_width, args.right_width
          )
          trial_status, trial_coefficients, trial_seconds = solve_fixed_forest(
            env, features, valid, representatives,
            coefficient_bound=args.coefficient_bound,
            timeout=args.forest_timeout,
            seed=args.seed + int(row["generation_index"]) * 97,
          )
          seconds += trial_seconds
          forest_statuses[f"anchor_{trial_status}"] += 1
          if trial_status == "sat":
            status = "sat"
            coefficients = trial_coefficients
        for trial in range(args.forest_trials):
          if status == "sat":
            break
          representatives = forest_representatives(
            left, right, left_bits, right_bits, forest_rng, trial
          )
          if not representatives:
            forest_statuses["missing_semantic"] += 1
            status = "invalid_relation"
            break
          trial_status, trial_coefficients, trial_seconds = solve_fixed_forest(
            env, features, valid, representatives,
            coefficient_bound=args.coefficient_bound,
            timeout=args.forest_timeout,
            seed=args.seed + int(row["generation_index"]) * 101 + trial,
          )
          seconds += trial_seconds
          forest_statuses[trial_status] += 1
          if trial_status == "sat":
            status = "sat"
            coefficients = trial_coefficients
            break
          if trial_status == "timeout":
            status = "forest_timeout"
        if status != "sat" and args.guided_forest_trials > 0:
          guide_status, guide_energies, guide_seconds = projected_lp_energy(
            env, features, valid, groups,
            coefficient_bound=args.coefficient_bound,
            timeout=args.guide_timeout,
            seed=args.seed + int(row["generation_index"]),
          )
          seconds += guide_seconds
          forest_statuses[f"guide_{guide_status}"] += 1
          if guide_status == "survivor":
            for trial in range(args.guided_forest_trials):
              representatives = guided_representatives(
                features, groups, guide_energies, trial,
                args.seed + int(row["generation_index"]),
                args.coefficient_bound,
              )
              trial_status, trial_coefficients, trial_seconds = solve_fixed_forest(
                env, features, valid, representatives,
                coefficient_bound=args.coefficient_bound,
                timeout=args.forest_timeout,
                seed=args.seed + int(row["generation_index"]) * 1009 + trial,
              )
              seconds += trial_seconds
              forest_statuses[f"guided_{trial_status}"] += 1
              if trial_status == "sat":
                status = "sat"
                coefficients = trial_coefficients
                break
              status = (
                "guided_forest_timeout" if trial_status == "timeout"
                else "guided_forest_unsat"
              )
        # Fall back to the full existential model only if explicitly budgeted.
        if status != "sat" and (args.grouped_fallback or args.integer_timeout > 0):
          status, coefficients, rounds, fallback_seconds = solve_pair(
            env, features, valid, groups,
          coefficient_bound=args.coefficient_bound,
            relaxation_timeout=args.relaxation_timeout,
            integer_timeout=args.integer_timeout,
            rounding_trials=args.rounding_trials,
            rounding_timeout=args.rounding_timeout,
            separation_batch=0,
            seed=args.seed + int(row["generation_index"]),
            complement_invariant_energy=False,
          )
          seconds += fallback_seconds
        verified = False
        if status == "sat":
          verified = verify(features, valid, groups, list(map(int, coefficients)))
          if not verified:
            raise RuntimeError("SAT formula failed exhaustive verification")
        record = {
          **row, "status": status, "coefficients": coefficients,
          "verified": bool(verified), "rounds": int(rounds),
          "seconds": float(seconds),
          "forest_status_counts": dict(sorted(forest_statuses.items())),
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        existing[row["identity"]] = record
        processed += 1
        if verified:
          sat = record
          break
  finally:
    env.dispose()

  counts = Counter(row["status"] for row in existing.values())
  summary = {
    "format": "cryptoqubo.p23-compact-maxq2-radix-hunt.v1",
    "status": "sat" if sat else "bounded-search-no-sat",
    "modulus": MODULUS, "target": 1,
    "left_width": args.left_width, "right_width": args.right_width,
    "total_variables": args.left_width + args.right_width,
    "auxiliary_variables": 0, "coefficient_bound": args.coefficient_bound,
    "processed_total": len(existing), "processed_this_run": processed,
    "status_counts": dict(sorted(counts.items())),
    "elapsed_seconds": time.monotonic() - started,
    "certificate": sat,
    "timeouts_are_unknown": True,
  }
  temporary = args.output_dir / "summary.json.tmp"
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output_dir / "summary.json")
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
