#!/usr/bin/env python3
"""Audit existential raw-word multiplicity in every cached modular leaf."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def decoded_words(modulus: int, basis) -> dict[int, list[int]]:
  fibers = defaultdict(list)
  for word in range(1 << len(basis)):
    residue = sum(
      weight for bit, weight in enumerate(basis) if (word >> bit) & 1
    ) % modulus
    fibers[residue].append(word)
  return dict(fibers)


def histogram(values) -> dict[str, int]:
  return {
    str(value): count
    for value, count in sorted(Counter(values).items())
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--json", type=Path,
    default=Path("research_results/fixed_modular_qubo/fiber_ambiguity_audit.json"),
  )
  parser.add_argument(
    "--text", type=Path,
    default=Path("research_results/fixed_modular_qubo/fiber_ambiguity_audit.txt"),
  )
  args = parser.parse_args()
  rows = []
  for (modulus, target, square), entry in sorted(load_modular_cache(args.cache).items()):
    left = decoded_words(modulus, entry[2])
    right = decoded_words(modulus, entry[4] if square else entry[3])
    valid = {
      (first, second)
      for first in left
      for second in right
      if (
        first * first % modulus == second
        if square else first * second % modulus == target % modulus
      )
    }
    candidates = {
      semantic: len(left[semantic[0]]) * len(right[semantic[1]])
      for semantic in valid
    }
    zeros = Counter()
    for first_raw, second_raw, output_raw in entry[5]:
      if square:
        first = sum(
          weight for bit, weight in enumerate(entry[2])
          if (first_raw >> bit) & 1
        ) % modulus
        second = sum(
          weight for bit, weight in enumerate(entry[4])
          if (output_raw >> bit) & 1
        ) % modulus
      else:
        first = sum(
          weight for bit, weight in enumerate(entry[2])
          if (first_raw >> bit) & 1
        ) % modulus
        second = sum(
          weight for bit, weight in enumerate(entry[3])
          if (second_raw >> bit) & 1
        ) % modulus
      zeros[first, second] += 1
    missing = sorted(valid - zeros.keys())
    row = {
      "modulus": modulus,
      "target": target,
      "square": square,
      "semantic_fibers": len(valid),
      "ambiguous_candidate_fibers": sum(value > 1 for value in candidates.values()),
      "multiple_zero_fibers": sum(zeros[key] > 1 for key in valid),
      "candidate_multiplicity_histogram": histogram(candidates.values()),
      "zero_multiplicity_histogram": histogram(zeros[key] for key in valid),
      "maximum_candidates_in_fiber": max(candidates.values(), default=0),
      "maximum_zeros_in_fiber": max((zeros[key] for key in valid), default=0),
      "missing_semantic_fibers": [list(pair) for pair in missing],
    }
    rows.append(row)
  if any(row["missing_semantic_fibers"] for row in rows):
    raise AssertionError("cache has an uncovered valid semantic fiber")
  args.json.parent.mkdir(parents=True, exist_ok=True)
  args.json.write_text(json.dumps({
    "format": "cryptoqubo.modular-fiber-ambiguity-audit.v1",
    "semantics": (
      "Each valid residue pair requires at least one zero raw-word witness; "
      "other raw representatives in the same semantic fiber may be positive."
    ),
    "rows": rows,
  }, indent=2) + "\n", encoding="utf-8")
  lines = [
    "# Modular cache existential-fiber audit",
    "# ambiguous=candidate raw multiplicity>1; multizero=zero witnesses>1",
  ]
  for row in rows:
    relation = "square" if row["square"] else f"k={row['target']}"
    lines.append(
      f"n={row['modulus']} {relation} fibers={row['semantic_fibers']} "
      f"ambiguous={row['ambiguous_candidate_fibers']} "
      f"multizero={row['multiple_zero_fibers']} "
      f"max_candidates={row['maximum_candidates_in_fiber']} "
      f"max_zeros={row['maximum_zeros_in_fiber']}"
    )
  args.text.write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(json.dumps({
    "entries": len(rows),
    "entries_with_candidate_ambiguity": sum(
      row["ambiguous_candidate_fibers"] > 0 for row in rows
    ),
    "entries_with_multiple_zeros": sum(
      row["multiple_zero_fibers"] > 0 for row in rows
    ),
    "text": str(args.text),
  }))


if __name__ == "__main__":
  main()
