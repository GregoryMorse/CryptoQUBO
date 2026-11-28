#!/usr/bin/env python3
"""Rank target codebook rows by transferred collision-threshold rules."""

from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from analyze_collision_rewrite_scaling import threshold_rules
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem


def loss_fraction(word, alternatives, opposite, rules) -> tuple[int, int]:
  losses = 0
  comparisons = 0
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
    comparisons += 1
    if word[mask.index(1)] != int(score > 0):
      losses += 1
  return losses, comparisons


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", required=True)
  parser.add_argument("--right-basis")
  parser.add_argument("--sources", default="59,61,67,71")
  parser.add_argument("--top-k", type=int, default=4)
  parser.add_argument(
    "--results", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if args.top_k < 1:
    raise ValueError("top-k must be positive")
  parse_basis = lambda text: tuple(int(value) for value in text.split(","))
  left_basis = parse_basis(args.left_basis)
  right_basis = parse_basis(args.right_basis or args.left_basis)
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, left_basis, right_basis
  )
  source_primes = tuple(
    int(value) for value in args.sources.split(",") if value
  )
  source_rules = []
  for prime in source_primes:
    audit = json.loads((args.results / (
      f"p{prime}_collision_rewrite_audit_20260804.json"
    )).read_text(encoding="utf-8"))
    if audit["left"]["width"] != len(left_basis):
      raise ValueError(f"source {prime} has a different width")
    source_rules.append((
      threshold_rules(audit["left"]), threshold_rules(audit["right"])
    ))

  side_groups = []
  for basis in (left_basis, right_basis):
    groups = defaultdict(list)
    for word in product((0, 1), repeat=len(basis)):
      residue = sum(a * b for a, b in zip(word, basis)) % args.modulus
      groups[residue].append(word)
    side_groups.append({
      value: tuple(words) for value, words in groups.items()
    })
  left_groups, right_groups = side_groups
  ranked = {}
  score_summaries = {}
  for semantic, rows in sorted(problem.semantic_groups().items()):
    left_value, right_value = semantic
    scored = []
    for row in rows:
      left = row[:len(left_basis)]
      right = row[len(left_basis):]
      fractions = []
      total_losses = 0
      zero_sources = 0
      for left_rules, right_rules in source_rules:
        left_loss, left_count = loss_fraction(
          left, left_groups[left_value], right, left_rules
        )
        right_loss, right_count = loss_fraction(
          right, right_groups[right_value], left, right_rules
        )
        loss = left_loss + right_loss
        count = left_count + right_count
        fractions.append(loss / count if count else 0.0)
        total_losses += loss
        zero_sources += int(loss == 0)
      score = (
        sum(fractions) / len(fractions),
        -zero_sources,
        total_losses,
        abs(sum(left) - sum(right)),
        sum(row),
        row,
      )
      scored.append((score, row))
    scored.sort()
    ranked[semantic] = tuple(row for _score, row in scored[:args.top_k])
    score_summaries[semantic] = {
      "best_mean_loss_fraction": float(scored[0][0][0]),
      "best_zero_sources": int(-scored[0][0][1]),
      "full_candidates": len(rows),
    }

  # Preserve the exact global-complement involution even when scores tie.
  symmetrized = {}
  for semantic, rows in ranked.items():
    partner = (
      (-semantic[0]) % args.modulus,
      (-semantic[1]) % args.modulus,
    )
    complements = tuple(
      tuple(1 - bit for bit in row) for row in ranked[partner]
    )
    symmetrized[semantic] = tuple(dict.fromkeys((*rows, *complements)))

  candidate_counts = [len(rows) for rows in symmetrized.values()]
  result = {
    "format": "cryptoqubo.collision-rule-ranked-candidates.v1",
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "source_primes": list(source_primes),
    "requested_top_k": args.top_k,
    "complement_symmetrized": True,
    "minimum_candidates_per_fiber": min(candidate_counts),
    "mean_candidates_per_fiber": sum(candidate_counts) / len(candidate_counts),
    "maximum_candidates_per_fiber": max(candidate_counts),
    "candidate_groups": [
      {
        "semantic": list(semantic),
        "rows": [list(row) for row in rows],
        **score_summaries[semantic],
      }
      for semantic, rows in sorted(symmetrized.items())
    ],
  }
  rendered = json.dumps(result, indent=2) + "\n"
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(rendered, encoding="utf-8")
  print(json.dumps({
    key: value for key, value in result.items() if key != "candidate_groups"
  }, indent=2))


if __name__ == "__main__":
  main()
