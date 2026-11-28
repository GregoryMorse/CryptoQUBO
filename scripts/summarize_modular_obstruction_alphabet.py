#!/usr/bin/env python3
"""Census exact modular Farkas state predicates by permutation invariants.

The reported signature is invariant under relabeling the valid rows. Distinct
signatures are therefore certainly inequivalent templates. Equal signatures
need not be equivalent, so the class count is an exact lower bound rather
than an asserted canonical classification.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path


FORMAT = "cryptoqubo.modular-farkas-state-constraint.v2"


def predicate_signature(payload: dict) -> tuple:
  """Return a cheap row-permutation invariant of a forbidden predicate."""

  valid_pairs = tuple(tuple(map(int, row)) for row in payload["valid_pairs"])
  arity = len(valid_pairs)
  forbidden = tuple(map(int, payload["forbidden_colorings"]))
  weight_histogram = tuple(
    sum(mask.bit_count() == weight for mask in forbidden)
    for weight in range(arity + 1)
  )
  coordinate_counts = tuple(sorted(
    sum((mask >> index) & 1 for mask in forbidden)
    for index in range(arity)
  ))
  pair_counts = tuple(sorted(
    sum(((mask >> first) & 1) and ((mask >> second) & 1)
        for mask in forbidden)
    for first in range(arity)
    for second in range(first + 1, arity)
  ))
  return (
    arity,
    len(forbidden),
    weight_histogram,
    coordinate_counts,
    pair_counts,
  )


def _constraint_files(paths: list[Path]) -> tuple[Path, ...]:
  files = []
  for path in paths:
    if path.is_dir():
      files.extend(path.rglob("constraint_*.json"))
    elif path.is_file():
      files.append(path)
    else:
      raise FileNotFoundError(path)
  return tuple(sorted(set(file.resolve() for file in files)))


def summarize(paths: list[Path]) -> dict:
  records = []
  for path in _constraint_files(paths):
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("format") != FORMAT:
      continue
    signature = predicate_signature(payload)
    records.append((path, payload, signature))
  if not records:
    raise ValueError("no exact modular Farkas state constraints found")

  signature_counts = Counter(signature for _path, _payload, signature in records)
  arity_forbidden = Counter(
    (signature[0], signature[1]) for signature in signature_counts.elements()
  )
  classes = []
  for signature, count in sorted(signature_counts.items()):
    arity, forbidden, weights, coordinates, pairs = signature
    classes.append({
      "arity": arity,
      "forbidden_count": forbidden,
      "weight_histogram": weights,
      "coordinate_count_multiset": coordinates,
      "pair_count_multiset": pairs,
      "occurrences": count,
    })
  return {
    "format": "cryptoqubo.modular-obstruction-alphabet-census.v1",
    "sources": tuple(path.as_posix() for path, _payload, _signature in records),
    "moduli": tuple(sorted({int(payload["modulus"])
                             for _path, payload, _signature in records})),
    "constraint_count": len(records),
    "minimum_inequivalent_templates": len(signature_counts),
    "arity_minimum": min(signature[0] for signature in signature_counts),
    "arity_maximum": max(signature[0] for signature in signature_counts),
    "arity_forbidden_histogram": tuple(
      {"arity": arity, "forbidden_count": forbidden, "occurrences": count}
      for (arity, forbidden), count in sorted(arity_forbidden.items())
    ),
    "classes": tuple(classes),
    "classification_complete": False,
    "finite_uniform_alphabet_proved": False,
    "interpretation": (
      "Distinct signatures prove inequivalence under row permutation; equal "
      "signatures may still split. This is a lower bound on the realized "
      "template alphabet, not a proof that the alphabet is finite across widths."
    ),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("paths", type=Path, nargs="+")
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  result = summarize(args.paths)
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
