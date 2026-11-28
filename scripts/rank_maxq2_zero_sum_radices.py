#!/usr/bin/env python3
"""Rank compact max-|Q|<=2 radix pairs by transferable additive structure.

This is an experimental *ranking* lane, not a feasibility oracle.  It learns
signed subset-sum/cube-collision patterns from exhaustively verified p=17 and
p=19 max-Q2 certificates, holds p=19 out while fitting p=17 as a transfer
control, and ranks width-five p=23 unit-covering radices.  Every proposed pair
retains the relative unit-scaling phase.  Optional exact fixed-basis Gurobi
solves decide a small ranked portfolio and matched random controls.

No structural score prunes a radix or proves (un)satisfiability.  A timeout is
reported as unknown.  SAT records are exhaustively checked over all 2^10 raw
assignments by the same verifier used by the basis catalog.
"""

from __future__ import annotations

import argparse
from collections import Counter
import functools
import itertools
import json
import math
from pathlib import Path
import random
import sys
from typing import Iterable, Mapping, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases
from scripts.generate_qubo_mod_maxq2_cache import (
  collect_candidates,
  subset_residues,
  unit_residues,
  verify_candidate,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)


DEFAULT_OUTPUT_DIR = (
  ROOT / "research_results" / "maxq2_tournament" / "group_rank_lane"
)


def unit_scale_orbit(basis: Sequence[int], modulus: int) -> tuple[tuple[int, ...], ...]:
  """Sorted coordinate representatives under multiplication by a unit."""
  return tuple(sorted({
    tuple(sorted((unit * int(weight)) % modulus for weight in basis))
    for unit in unit_residues(modulus)
  }))


def normalize_radix(basis: Sequence[int], modulus: int) -> tuple[int, ...]:
  """Canonical individual radix representative under unit scaling/permutation."""
  return unit_scale_orbit(basis, modulus)[0]


def canonical_pair(
    left: Sequence[int], right: Sequence[int], modulus: int,
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  """Canonicalize only sound product symmetries.

  The safe action is (L,R)->(tL,t^-1 R), plus whole-side swap.  Independent
  normalization of both sides is deliberately not used: it changes the
  relative unit phase and can change max-Q2 feasibility for target one.
  """
  candidates = []
  for unit in unit_residues(modulus):
    inverse = pow(unit, -1, modulus)
    first = tuple(sorted(unit * int(value) % modulus for value in left))
    second = tuple(sorted(inverse * int(value) % modulus for value in right))
    candidates.append((first, second))
    candidates.append((second, first))
  return min(candidates)


@functools.lru_cache(maxsize=None)
def signed_zero_relations(
    basis: Sequence[int], modulus: int,
) -> frozenset[tuple[int, ...]]:
  """Return sign-normalized {-1,0,1} subset-difference relations."""
  result = set()
  for relation in itertools.product((-1, 0, 1), repeat=len(basis)):
    if not any(relation):
      continue
    first = next(value for value in relation if value)
    if first < 0:  # quotient the relation and its negation
      continue
    if sum(value * weight for value, weight in zip(relation, basis)) % modulus == 0:
      result.add(tuple(relation))
  return frozenset(result)


def permute_relation(
    relation: Sequence[int], permutation: Sequence[int],
) -> tuple[int, ...]:
  permuted = tuple(relation[index] for index in permutation)
  # Coordinate permutation can move a negative entry ahead of the positive
  # entry used to choose the relation's +/- representative.  Renormalize.
  if next(value for value in permuted if value) < 0:
    permuted = tuple(-value for value in permuted)
  return permuted


@functools.lru_cache(maxsize=None)
def permuted_relation_sets(
    basis: Sequence[int], modulus: int,
) -> tuple[frozenset[tuple[int, ...]], ...]:
  relations = signed_zero_relations(basis, modulus)
  variants = {
    frozenset(permute_relation(relation, permutation) for relation in relations)
    for permutation in itertools.permutations(range(len(basis)))
  }
  return tuple(sorted(variants, key=lambda item: tuple(sorted(item))))


@functools.lru_cache(maxsize=None)
def canonical_relation_signature(
    basis: Sequence[int], modulus: int,
) -> tuple[tuple[int, ...], ...]:
  """Exact collision-relation signature under coordinate permutations."""
  return min(tuple(sorted(variant)) for variant in permuted_relation_sets(basis, modulus))


@functools.lru_cache(maxsize=None)
def maximum_relation_jaccard(
    first: Sequence[int], first_modulus: int,
    second: Sequence[int], second_modulus: int,
) -> float:
  """Best relation-set Jaccard score over all coordinate identifications."""
  left = signed_zero_relations(first, first_modulus)
  if not left:
    return 1.0 if not signed_zero_relations(second, second_modulus) else 0.0
  best = 0.0
  for right in permuted_relation_sets(second, second_modulus):
    union = len(left | right)
    best = max(best, len(left & right) / union if union else 1.0)
  return best


@functools.lru_cache(maxsize=None)
def decode_fibers(basis: Sequence[int], modulus: int) -> tuple[tuple[int, ...], ...]:
  fibers = [[] for _ in range(modulus)]
  for word in range(1 << len(basis)):
    residue = sum(
      weight for bit, weight in enumerate(basis) if word & (1 << bit)
    ) % modulus
    fibers[residue].append(word)
  return tuple(tuple(words) for words in fibers)


@functools.lru_cache(maxsize=None)
def radix_profile(basis: Sequence[int], modulus: int) -> dict:
  relations = signed_zero_relations(basis, modulus)
  relation_spectrum = Counter()
  for relation in relations:
    positive = sum(value > 0 for value in relation)
    negative = sum(value < 0 for value in relation)
    relation_spectrum[(positive + negative, positive, negative)] += 1
  fibers = decode_fibers(basis, modulus)
  fiber_histogram = Counter(map(len, fibers))
  collision_distances = Counter()
  for fiber in fibers:
    for first_index, first in enumerate(fiber):
      for second in fiber[first_index + 1:]:
        collision_distances[(first ^ second).bit_count()] += 1
  return {
    "relation_count": len(relations),
    "relation_spectrum": tuple(sorted(
      (support, positive, negative, count)
      for (support, positive, negative), count in relation_spectrum.items()
    )),
    "fiber_histogram": tuple(sorted(fiber_histogram.items())),
    "collision_distance_histogram": tuple(sorted(collision_distances.items())),
    "maximum_fiber": max(map(len, fibers)),
    "covered_residues": sum(bool(fiber) for fiber in fibers),
  }


def _histogram_distance(first: Iterable[tuple], second: Iterable[tuple]) -> float:
  left = {tuple(item[:-1]): item[-1] for item in first}
  right = {tuple(item[:-1]): item[-1] for item in second}
  keys = set(left) | set(right)
  denominator = sum(left.values()) + sum(right.values())
  if not denominator:
    return 0.0
  return sum(abs(left.get(key, 0) - right.get(key, 0)) for key in keys) / denominator


@functools.lru_cache(maxsize=None)
def basis_similarity(
    candidate: Sequence[int], modulus: int,
    template: Sequence[int], template_modulus: int,
) -> float:
  """Near-template score; useful only for ranking."""
  jaccard = maximum_relation_jaccard(candidate, modulus, template, template_modulus)
  candidate_profile = radix_profile(candidate, modulus)
  template_profile = radix_profile(template, template_modulus)
  spectrum = 1.0 - _histogram_distance(
    candidate_profile["relation_spectrum"], template_profile["relation_spectrum"]
  )
  collision = 1.0 - _histogram_distance(
    candidate_profile["collision_distance_histogram"],
    template_profile["collision_distance_histogram"],
  )
  return 0.65 * jaccard + 0.20 * spectrum + 0.15 * collision


@functools.lru_cache(maxsize=None)
def pair_fiber_profile(
    left: Sequence[int], right: Sequence[int], modulus: int,
) -> tuple[int, ...]:
  left_fibers = decode_fibers(left, modulus)
  right_fibers = decode_fibers(right, modulus)
  return tuple(sorted(
    len(left_fibers[unit]) * len(right_fibers[pow(unit, -1, modulus)])
    for unit in sorted(unit_residues(modulus))
  ))


def quantile_distance(first: Sequence[int], second: Sequence[int], samples: int = 16) -> float:
  """Scale-free L1 distance between empirical quantile functions."""
  if not first or not second:
    return 1.0
  left = np.asarray(sorted(first), dtype=float)
  right = np.asarray(sorted(second), dtype=float)
  positions = np.linspace(0.0, 1.0, samples)
  left_q = np.quantile(left, positions)
  right_q = np.quantile(right, positions)
  scale = max(float(np.mean(left_q) + np.mean(right_q)), 1.0)
  return float(np.mean(np.abs(left_q - right_q)) / scale)


def verified_training_pairs() -> tuple[list[dict], list[str]]:
  """Load and independently verify every distinct p=17/19 max-Q2 record."""
  records = collect_candidates()
  accepted = []
  rejected = []
  seen = set()
  for modulus in (17, 19):
    for candidate in records.get(modulus, []):
      identity = (
        modulus, tuple(candidate["left_basis"]), tuple(candidate["right_basis"]),
        tuple(candidate["coefficients"]),
      )
      if identity in seen:
        continue
      seen.add(identity)
      try:
        verify_candidate(candidate)
      except ValueError as error:
        rejected.append(f"{candidate['source']}: {error}")
        continue
      left, right = canonical_pair(
        candidate["left_basis"], candidate["right_basis"], modulus
      )
      accepted.append({
        "modulus": modulus,
        "left_basis": left,
        "right_basis": right,
        "source": candidate["source"],
      })
  return accepted, rejected


def enumerate_radix_classes(modulus: int, width: int) -> list[tuple[int, ...]]:
  """All unit-covering nonzero radix classes emitted by find_valid_bases.

  ``cover=units, nowrap=False`` is stronger than merely covering one selected
  minterm in each semantic group: it requires every unit on the side.  That is
  the intended unit-leaf contract here and is stated in output metadata.
  """
  units = unit_residues(modulus)
  raw = find_valid_bases(modulus, width, cover=units, nowrap=False)
  classes = {
    normalize_radix(tuple(map(int, basis)), modulus)
    for basis in raw
    if all(int(weight) % modulus for weight in basis)
  }
  return sorted(classes)


def rank_bases(
    classes: Sequence[tuple[int, ...]], modulus: int,
    templates: Sequence[tuple[int, tuple[int, ...]]],
) -> list[dict]:
  result = []
  for basis in classes:
    similarities = [
      basis_similarity(basis, modulus, template, template_modulus)
      for template_modulus, template in templates
    ]
    profile = radix_profile(basis, modulus)
    result.append({
      "basis": basis,
      "score": max(similarities, default=0.0),
      "mean_top3_score": (
        sum(sorted(similarities, reverse=True)[:3]) / min(3, len(similarities))
        if similarities else 0.0
      ),
      "exact_relation_template": any(
        canonical_relation_signature(basis, modulus)
        == canonical_relation_signature(template, template_modulus)
        for template_modulus, template in templates
      ),
      "profile": profile,
    })
  return sorted(
    result,
    key=lambda row: (-row["score"], -row["mean_top3_score"], row["basis"]),
  )


def heldout_report(training_pairs: Sequence[Mapping]) -> dict:
  p17_templates = sorted({
    tuple(pair[side])
    for pair in training_pairs if pair["modulus"] == 17
    for side in ("left_basis", "right_basis")
  })
  p19_positive = {
    normalize_radix(pair[side], 19)
    for pair in training_pairs if pair["modulus"] == 19
    for side in ("left_basis", "right_basis")
  }
  classes = enumerate_radix_classes(19, 5)
  ranking = rank_bases(classes, 19, [(17, basis) for basis in p17_templates])
  positions = {
    row["basis"]: index + 1 for index, row in enumerate(ranking)
  }
  positive_ranks = sorted(positions[basis] for basis in p19_positive if basis in positions)
  cutoff = max(1, math.ceil(len(classes) / 10))
  top_hits = sum(rank <= cutoff for rank in positive_ranks)
  return {
    "training_modulus": 17,
    "heldout_modulus": 19,
    "candidate_classes": len(classes),
    "positive_classes": len(p19_positive),
    "positive_ranks": positive_ranks,
    "positive_percentiles": [rank / len(classes) for rank in positive_ranks],
    "top_decile_cutoff": cutoff,
    "top_decile_positive_hits": top_hits,
    "random_expected_hits": len(positive_ranks) * cutoff / len(classes),
    "interpretation": (
      "Ranking control only; verified positives are not a complete label set, "
      "so this cannot estimate false-positive or false-negative rates."
    ),
  }


def candidate_pair_rows(
    basis_ranking: Sequence[Mapping], modulus: int,
    training_pairs: Sequence[Mapping], beam_width: int,
) -> list[dict]:
  """Enumerate relative phases for a structural beam and rank pair geometry."""
  selected = [tuple(row["basis"]) for row in basis_ranking[:beam_width]]
  side_scores = {tuple(row["basis"]): float(row["score"]) for row in basis_ranking}
  templates = [pair for pair in training_pairs if pair["modulus"] in (17, 19)]
  seen = set()
  rows = []
  for first_index, left_class in enumerate(selected):
    for right_class in selected[first_index:]:
      for phase in sorted(unit_residues(modulus)):
        right = tuple(sorted(phase * weight % modulus for weight in right_class))
        left, oriented_right = canonical_pair(left_class, right, modulus)
        identity = (left, oriented_right)
        if identity in seen:
          continue
        seen.add(identity)
        fiber_profile = pair_fiber_profile(left, oriented_right, modulus)
        best_template_score = 0.0
        for template in templates:
          template_modulus = int(template["modulus"])
          for template_left, template_right in (
              (template["left_basis"], template["right_basis"]),
              (template["right_basis"], template["left_basis"]),
          ):
            side = 0.5 * (
              basis_similarity(left, modulus, template_left, template_modulus)
              + basis_similarity(
                oriented_right, modulus, template_right, template_modulus
              )
            )
            fiber = 1.0 - min(
              1.0,
              quantile_distance(
                fiber_profile,
                pair_fiber_profile(template_left, template_right, template_modulus),
              ),
            )
            best_template_score = max(best_template_score, 0.8 * side + 0.2 * fiber)
        nuisance = (
          len(signed_zero_relations(left, modulus))
          + len(signed_zero_relations(oriented_right, modulus)),
          max(radix_profile(left, modulus)["maximum_fiber"],
              radix_profile(oriented_right, modulus)["maximum_fiber"]),
          sum(fiber_profile),
          max(fiber_profile),
        )
        rows.append({
          "left_basis": left,
          "right_basis": oriented_right,
          "score": best_template_score,
          "individual_score": 0.5 * (
            side_scores[normalize_radix(left, modulus)]
            + side_scores[normalize_radix(oriented_right, modulus)]
          ),
          "fiber_profile": fiber_profile,
          "nuisance": nuisance,
        })
  return sorted(rows, key=lambda row: (-row["score"], -row["individual_score"], row["left_basis"], row["right_basis"]))


def diverse_treatment(rows: Sequence[Mapping], count: int) -> list[dict]:
  selected = []
  usage = Counter()
  for row in rows:
    left = tuple(row["left_basis"])
    right = tuple(row["right_basis"])
    if usage[left] >= 2 or usage[right] >= 2:
      continue
    selected.append(dict(row))
    usage[left] += 1
    usage[right] += 1
    if len(selected) == count:
      break
  return selected


def nuisance_distance(first: Sequence[int], second: Sequence[int]) -> float:
  scales = (25.0, 2.0, 100.0, 8.0)
  return sum(abs(a - b) / scale for a, b, scale in zip(first, second, scales))


def matched_controls(
    all_rows: Sequence[Mapping], treatment: Sequence[Mapping], seed: int,
) -> list[dict]:
  """Match easy collision/fiber covariates while avoiding the ranked head."""
  rng = random.Random(seed)
  treatment_ids = {
    (tuple(row["left_basis"]), tuple(row["right_basis"])) for row in treatment
  }
  # Controls come from below the median transfer score, so the comparison
  # actually discriminates the predictor while nuisance covariates are close.
  median_score = float(np.median([row["score"] for row in all_rows]))
  pool = [
    row for row in all_rows
    if (tuple(row["left_basis"]), tuple(row["right_basis"])) not in treatment_ids
    and row["score"] <= median_score
  ]
  rng.shuffle(pool)
  controls = []
  used = set()
  for target in treatment:
    eligible = [
      row for row in pool
      if (tuple(row["left_basis"]), tuple(row["right_basis"])) not in used
    ]
    if not eligible:
      break
    control = min(
      eligible,
      key=lambda row: (
        nuisance_distance(row["nuisance"], target["nuisance"]),
        row["left_basis"], row["right_basis"],
      ),
    )
    used.add((tuple(control["left_basis"]), tuple(control["right_basis"])))
    controls.append(dict(control))
  return controls


def stratified_phase_portfolio(
    classes: Sequence[tuple[int, ...]], modulus: int, count: int, seed: int,
    excluded: set[tuple[tuple[int, ...], tuple[int, ...]]] | None = None,
    sample_count: int = 25_000,
) -> list[dict]:
  """Sample pair orbits across collision, fiber, and relative-phase strata."""
  rng = random.Random(seed)
  excluded = excluded or set()
  units = sorted(unit_residues(modulus))
  candidates = {}
  for _ in range(sample_count):
    first = rng.choice(classes)
    second = rng.choice(classes)
    phase = rng.choice(units)
    oriented = tuple(sorted(phase * weight % modulus for weight in second))
    left, right = canonical_pair(first, oriented, modulus)
    identity = (left, right)
    if identity in excluded or identity in candidates:
      continue
    left_profile = radix_profile(left, modulus)
    right_profile = radix_profile(right, modulus)
    fiber_profile = pair_fiber_profile(left, right, modulus)
    left_sum = sum(left) % modulus
    right_sum = sum(right) % modulus
    relation_pair = tuple(sorted((
      left_profile["relation_count"], right_profile["relation_count"]
    )))
    maximum_fiber_pair = tuple(sorted((
      left_profile["maximum_fiber"], right_profile["maximum_fiber"]
    )))
    stratum = (
      relation_pair,
      maximum_fiber_pair,
      tuple(sorted((left_sum == 0, right_sum == 0))),
      left_sum * right_sum % modulus,
      sum(fiber_profile),
      max(fiber_profile),
    )
    candidates[identity] = {
      "left_basis": left,
      "right_basis": right,
      "score": None,
      "individual_score": None,
      "fiber_profile": fiber_profile,
      "nuisance": (
        sum(relation_pair), max(maximum_fiber_pair),
        sum(fiber_profile), max(fiber_profile),
      ),
      "stratum": stratum,
      "arm": "stratified-phase-control",
    }
  by_stratum = {}
  for row in candidates.values():
    by_stratum.setdefault(tuple(row["stratum"]), []).append(row)
  for rows in by_stratum.values():
    rng.shuffle(rows)
  # Prefer rare structural strata first, then make additional passes.  This
  # prevents the dominant sum-zero template from occupying the whole sample.
  order = sorted(by_stratum, key=lambda key: (len(by_stratum[key]), key))
  selected = []
  depth = 0
  while len(selected) < count:
    added = False
    for key in order:
      rows = by_stratum[key]
      if depth < len(rows):
        selected.append(rows[depth])
        added = True
        if len(selected) == count:
          break
    if not added:
      break
    depth += 1
  return selected


def solve_portfolio(
    portfolio: Sequence[Mapping], modulus: int,
    relaxation_timeout: float, integer_timeout: float, seed: int,
) -> list[dict]:
  import gurobipy as gp

  variable_count = len(portfolio[0]["left_basis"]) + len(portfolio[0]["right_basis"])
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.start()
  results = []
  try:
    for index, item in enumerate(portfolio):
      left = tuple(map(int, item["left_basis"]))
      right = tuple(map(int, item["right_basis"]))
      valid_rows, groups = relation_rows(modulus, left, right, "product", 1, bits)
      status, coefficients, rounds, seconds = solve_pair(
        env, features, valid_rows, groups,
        coefficient_bound=2,
        relaxation_timeout=relaxation_timeout,
        integer_timeout=integer_timeout,
        rounding_trials=4,
        rounding_timeout=min(0.5, relaxation_timeout),
        separation_batch=0,
        seed=seed + index,
        complement_invariant_energy=False,
      )
      verified = False
      if status == "sat":
        verified = bool(coefficients) and verify(
          features, valid_rows, groups, list(map(int, coefficients))
        )
        if not verified:
          raise RuntimeError("solver returned a non-verifying SAT certificate")
      results.append({
        **dict(item),
        "status": status,
        "coefficients": coefficients,
        "verified": verified,
        "rounds": rounds,
        "seconds": seconds,
      })
  finally:
    env.dispose()
  return results


def json_ready(value):
  if isinstance(value, dict):
    return {str(key): json_ready(item) for key, item in value.items()}
  if isinstance(value, (tuple, list)):
    return [json_ready(item) for item in value]
  if isinstance(value, np.generic):
    return value.item()
  return value


def write_json(path: Path, payload) -> None:
  path.write_text(json.dumps(json_ready(payload), indent=2) + "\n", encoding="utf-8")


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--modulus", type=int, default=23)
  parser.add_argument("--width", type=int, default=5)
  parser.add_argument("--beam-width", type=int, default=32)
  parser.add_argument("--portfolio-size", type=int, default=16)
  parser.add_argument("--solve", action="store_true")
  parser.add_argument("--stratified-only", action="store_true")
  parser.add_argument("--stratified-count", type=int, default=64)
  parser.add_argument("--exclude-portfolio", type=Path, action="append", default=[])
  parser.add_argument("--relaxation-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=8.0)
  parser.add_argument("--seed", type=int, default=20260810)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
  args = parser.parse_args()
  if args.modulus != 23 or args.width != 5:
    parser.error("this first-round transfer experiment is scoped to p=23 width 5")
  args.output_dir.mkdir(parents=True, exist_ok=True)

  if args.stratified_only:
    classes = enumerate_radix_classes(args.modulus, args.width)
    excluded = set()
    for path in args.exclude_portfolio:
      for row in json.loads(path.read_text(encoding="utf-8")):
        excluded.add((tuple(row["left_basis"]), tuple(row["right_basis"])))
    portfolio = stratified_phase_portfolio(
      classes, args.modulus, args.stratified_count, args.seed, excluded
    )
    write_json(args.output_dir / "portfolio.json", portfolio)
    report = {
      "format": "cryptoqubo.maxq2-group-rank.v1",
      "status": "stratified-portfolio-only",
      "soundness": {
        "warning": "Strata are diversity controls, not feasibility evidence.",
        "coverage_filter": "Every unit residue is represented on each side.",
      },
      "target": {
        "modulus": args.modulus,
        "width": args.width,
        "unit_scale_radix_classes": len(classes),
        "excluded_previous_pairs": len(excluded),
        "portfolio_count": len(portfolio),
        "distinct_strata": len({tuple(map(str, row["stratum"])) for row in portfolio}),
      },
    }
    if args.solve and portfolio:
      results = solve_portfolio(
        portfolio, args.modulus, args.relaxation_timeout,
        args.integer_timeout, args.seed,
      )
      with (args.output_dir / "solve_results.jsonl").open("w", encoding="utf-8") as handle:
        for result in results:
          handle.write(json.dumps(json_ready(result), separators=(",", ":")) + "\n")
      report["status"] = "exact-stratified-portfolio-complete"
      report["solve"] = {
        "status_counts": dict(Counter(row["status"] for row in results)),
        "verified_sat": sum(row["verified"] for row in results),
        "timeouts_are_unknown": True,
      }
    write_json(args.output_dir / "structural_report.json", report)
    print(json.dumps(json_ready(report), indent=2))
    return

  training_pairs, rejected = verified_training_pairs()
  templates = sorted({
    (int(pair["modulus"]), tuple(pair[side]))
    for pair in training_pairs
    for side in ("left_basis", "right_basis")
  })
  classes = enumerate_radix_classes(args.modulus, args.width)
  ranking = rank_bases(classes, args.modulus, templates)
  pair_rows = candidate_pair_rows(
    ranking, args.modulus, training_pairs, args.beam_width
  )
  treatment = diverse_treatment(pair_rows, args.portfolio_size)
  controls = matched_controls(pair_rows, treatment, args.seed)
  for row in treatment:
    row["arm"] = "transfer-ranked"
  for row in controls:
    row["arm"] = "matched-control"
  portfolio = [item for pair in itertools.zip_longest(treatment, controls) for item in pair if item]

  report = {
    "format": "cryptoqubo.maxq2-group-rank.v1",
    "status": "ranking-only" if not args.solve else "exact-portfolio-complete",
    "soundness": {
      "exact_symmetries": [
        "coordinate permutations within each side",
        "paired unit scaling (L,R)->(tL,t^-1R)",
        "whole-side swap",
      ],
      "ranking_only": [
        "signed-relation Jaccard",
        "additive relation spectra",
        "cube collision distances",
        "semantic fiber quantiles",
      ],
      "warning": "No score prunes candidates or proves QUBO feasibility.",
      "coverage_filter": "Every unit residue is represented on each side.",
    },
    "training": {
      "verified_pair_records": len(training_pairs),
      "rejected_records": rejected,
      "pairs_by_modulus": dict(Counter(pair["modulus"] for pair in training_pairs)),
      "unique_side_templates": len(templates),
    },
    "heldout_control": heldout_report(training_pairs),
    "target": {
      "modulus": args.modulus,
      "width": args.width,
      "unit_scale_radix_classes": len(classes),
      "beam_width": args.beam_width,
      "relative_phase_pairs_ranked": len(pair_rows),
      "treatment_count": len(treatment),
      "control_count": len(controls),
    },
  }
  write_json(args.output_dir / "structural_report.json", report)
  write_json(args.output_dir / "basis_ranking.json", ranking)
  write_json(args.output_dir / "portfolio.json", portfolio)

  if args.solve:
    results = solve_portfolio(
      portfolio, args.modulus, args.relaxation_timeout,
      args.integer_timeout, args.seed,
    )
    with (args.output_dir / "solve_results.jsonl").open("w", encoding="utf-8") as handle:
      for result in results:
        handle.write(json.dumps(json_ready(result), separators=(",", ":")) + "\n")
    status_counts = Counter(result["status"] for result in results)
    arm_status = {
      arm: dict(Counter(
        result["status"] for result in results if result["arm"] == arm
      ))
      for arm in ("transfer-ranked", "matched-control")
    }
    report["status"] = "exact-portfolio-complete"
    report["solve"] = {
      "status_counts": dict(status_counts),
      "arm_status_counts": arm_status,
      "verified_sat": sum(result["verified"] for result in results),
      "timeouts_are_unknown": True,
    }
    write_json(args.output_dir / "structural_report.json", report)
  print(json.dumps(json_ready(report), indent=2))


if __name__ == "__main__":
  main()
