#!/usr/bin/env python3
"""Measure collision-rule growth and literal cross-prime transfer.

Raw threshold coefficient vectors are generally non-unique LP vertices.  This
script therefore compares their induced rewrite systems: a source prime's
rules are applied unchanged to every target fiber of the same width, and the
number of paired unique normal forms is measured exactly.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


CATALOG_PRIMES = (41, 43, 47, 53, 59, 61, 67, 71, 73, 79)
P83_BASIS = (1, 1, 1, 1, 1, 5, 11, 20, 42)


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> index) & 1 for index in range(width))


def regression(x: np.ndarray, y: np.ndarray, degree: int) -> dict:
  design = np.column_stack([x ** power for power in range(degree + 1)])
  coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
  prediction = design @ coefficients
  residual = y - prediction
  rss = float(np.dot(residual, residual))
  tss = float(np.dot(y - np.mean(y), y - np.mean(y)))
  parameters = degree + 1
  observations = len(y)
  aic = (
    observations * math.log(max(rss / observations, 1e-300))
    + 2 * parameters
  )
  aicc = (
    aic + 2 * parameters * (parameters + 1)
    / (observations - parameters - 1)
    if observations > parameters + 1 else math.inf
  )
  loo_errors = []
  for omitted in range(observations):
    keep = np.arange(observations) != omitted
    fit, *_ = np.linalg.lstsq(design[keep], y[keep], rcond=None)
    loo_errors.append(float(y[omitted] - design[omitted] @ fit))
  return {
    "degree": degree,
    "coefficients_low_to_high": coefficients.tolist(),
    "rss": rss,
    "r_squared": 1.0 - rss / tss if tss else 1.0,
    "aic": aic,
    "aicc": aicc,
    "leave_one_out_rmse": float(np.sqrt(np.mean(np.square(loo_errors)))),
    "predictions": prediction.tolist(),
  }


def threshold_rules(audit_side: dict) -> dict:
  rules = {}
  for record in audit_side["records"]:
    if not record["selected_endpoint_observations"]:
      continue
    fit = record["threshold"]
    kind = "local"
    coordinates = tuple(record["context_coordinates"])
    if not fit["feasible"]:
      fit = record["opposite_operand_threshold"]
      kind = "opposite"
      coordinates = None
    if fit["feasible"]:
      rules[tuple(record["mask"])] = {
        "kind": kind,
        "coordinates": coordinates,
        "weights": tuple(map(float, fit["weights"])),
        "bias": float(fit["bias"]),
      }
  return rules


def is_sink(
    word: tuple[int, ...],
    alternatives: tuple[tuple[int, ...], ...],
    opposite: tuple[int, ...],
    rules: dict,
) -> bool:
  for other in alternatives:
    if other == word:
      continue
    mask = tuple(a ^ b for a, b in zip(word, other))
    rule = rules.get(mask)
    if rule is None:
      continue
    point = (
      tuple(word[index] for index in rule["coordinates"])
      if rule["kind"] == "local" else opposite
    )
    score = sum(
      weight * bit for weight, bit in zip(rule["weights"], point)
    ) + rule["bias"]
    desired = int(score > 0)
    pivot = mask.index(1)
    if word[pivot] != desired:
      return False
  return True


def target_data(entries: dict, prime: int) -> dict:
  if prime == 83:
    left_basis = right_basis = P83_BASIS
    selected = None
  else:
    entry = entries[(prime, 1, False)]
    left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
    left_width, right_width = map(int, entry[:2])
    selected = {}
    for left_word, right_word, auxiliary in entry[5]:
      if auxiliary:
        continue
      left = bits(left_word, left_width)
      right = bits(right_word, right_width)
      left_value = sum(a * b for a, b in zip(left, left_basis)) % prime
      right_value = sum(a * b for a, b in zip(right, right_basis)) % prime
      selected[(left_value, right_value)] = (left, right)
  grouped = []
  for basis in (left_basis, right_basis):
    side = defaultdict(list)
    for word in product((0, 1), repeat=len(basis)):
      value = sum(a * b for a, b in zip(word, basis)) % prime
      side[value].append(word)
    grouped.append({value: tuple(words) for value, words in side.items()})
  return {
    "left_basis": left_basis,
    "right_basis": right_basis,
    "groups": tuple(grouped),
    "selected": selected,
  }


def transfer(source: int, target: int, audits: dict, entries: dict) -> dict:
  source_audit = audits[source]
  left_rules = threshold_rules(source_audit["left"])
  right_rules = threshold_rules(source_audit["right"])
  target_payload = target_data(entries, target)
  left_groups, right_groups = target_payload["groups"]
  selected = target_payload["selected"]
  pair_counts = []
  selected_is_fixed = 0
  unique_matches = 0
  for left_value in range(1, target):
    right_value = pow(left_value, -1, target)
    fixed = []
    for left in left_groups[left_value]:
      for right in right_groups[right_value]:
        if (
            is_sink(left, left_groups[left_value], right, left_rules)
            and is_sink(right, right_groups[right_value], left, right_rules)
        ):
          fixed.append((left, right))
    pair_counts.append(len(fixed))
    if selected is not None:
      catalog = selected[(left_value, right_value)]
      if catalog in fixed:
        selected_is_fixed += 1
      if len(fixed) == 1 and fixed[0] == catalog:
        unique_matches += 1
  left_target_masks = {
    tuple(record["mask"]) for record in audits[target]["left"]["records"]
  } if target in audits else set(left_rules)
  right_target_masks = {
    tuple(record["mask"]) for record in audits[target]["right"]["records"]
  } if target in audits else set(right_rules)
  distribution = Counter(pair_counts)
  return {
    "source": source,
    "target": target,
    "width": len(target_payload["left_basis"]),
    "left_common_collision_masks": len(set(left_rules) & left_target_masks),
    "right_common_collision_masks": len(set(right_rules) & right_target_masks),
    "fibers": target - 1,
    "fibers_with_any_fixed_point": sum(count > 0 for count in pair_counts),
    "fibers_with_unique_fixed_point": sum(count == 1 for count in pair_counts),
    "fixed_point_count_distribution": dict(sorted(distribution.items())),
    "catalog_selected_pair_is_fixed": (
      None if selected is None else selected_is_fixed
    ),
    "unique_fixed_point_matches_catalog": (
      None if selected is None else unique_matches
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--results", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo",
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  audits = {
    prime: json.loads((args.results / (
      f"p{prime}_collision_rewrite_audit_20260804.json"
    )).read_text(encoding="utf-8"))
    for prime in CATALOG_PRIMES
  }
  count_rows = []
  for prime in (41, 43, 47, 53, 59, 61, 67, 73):
    audit = audits[prime]
    left = audit["left"]["threshold_rewrite_reconstruction"]
    right = audit["right"]["threshold_rewrite_reconstruction"]
    count_rows.append({
      "prime": prime,
      "width": int(audit["left"]["width"]),
      "left_rules": int(left["exact_minimum_rule_count"]),
      "right_rules": int(right["exact_minimum_rule_count"]),
      "total_rules": int(left["exact_minimum_rule_count"])
      + int(right["exact_minimum_rule_count"]),
    })
  x = np.asarray([row["width"] for row in count_rows], dtype=float)
  y = np.asarray([row["total_rules"] for row in count_rows], dtype=float)
  by_width = []
  for width in sorted(set(map(int, x))):
    values = [row["total_rules"] for row in count_rows if row["width"] == width]
    by_width.append({
      "width": width,
      "samples": len(values),
      "minimum": min(values),
      "mean": float(np.mean(values)),
      "maximum": max(values),
    })

  entries = load_modular_cache(args.cache)
  transfers = []
  groups = ((43, 47), (59, 61, 67, 71), (73, 79))
  for group in groups:
    for source in group:
      for target in group:
        transfers.append(transfer(source, target, audits, entries))
  for source in (59, 61, 67, 71):
    transfers.append(transfer(source, 83, audits, entries))

  result = {
    "format": "cryptoqubo.collision-rewrite-scaling.v1",
    "rule_count_rows": count_rows,
    "rule_count_by_width": by_width,
    "linear_fit": regression(x, y, 1),
    "quadratic_fit": regression(x, y, 2),
    "interpretation_warning": (
      "Rules are offline normal-form instructions and add no QUBO variables. "
      "Their count measures constructor-description complexity, not QUBO "
      "variable complexity. Same-width variation also makes an eight-point "
      "width-only asymptotic verdict premature."
    ),
    "literal_parameter_transfer": transfers,
  }
  rendered = json.dumps(result, indent=2) + "\n"
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
