#!/usr/bin/env python3
"""Verify and merge a compact bounded modular-leaf certificate.

Unlike the maxQ2 catalog, this frontier permits any coefficient bound and any
number of genuine existential state bits.  Selection remains lexicographic in
total variables, auxiliary count, max coefficient, support, and L1 norm.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
from typing import Mapping

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache, save_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.generate_qubo_mod_cache import cache_entry, cache_entry_score


DEFAULT_OUTPUT = (
  ROOT / "sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json"
)


def _sat_record(payload: Mapping) -> Mapping:
  """Extract a SAT certificate from a standalone or campaign JSON file."""
  if str(payload.get("status", "")).lower() == "sat":
    return payload
  records = payload.get("records")
  if isinstance(records, list):
    sat = [
      record for record in records
      if str(record.get("status", "")).lower() == "sat"
    ]
    if len(sat) == 1:
      return sat[0]
    if len(sat) > 1:
      return min(
        sat,
        key=lambda record: (
          int(record.get("max_abs_coefficient", 10**9)),
          int(record.get("nonzero", record.get("nonzero_coefficients", 10**9))),
          int(record.get("l1", record.get("coefficient_l1", 10**9))),
        ),
      )
  raise ValueError("input does not contain a SAT certificate")


def _field(record: Mapping, payload: Mapping, name: str, default=None):
  return record.get(name, payload.get(name, default))


def verified_entry(payload: Mapping) -> tuple[tuple[int, int, bool], tuple, dict]:
  """Exhaustively verify one certificate and return its cache entry."""
  record = _sat_record(payload)
  modulus = int(_field(record, payload, "modulus"))
  target = int(_field(record, payload, "target", 1))
  left_basis = tuple(map(int, _field(record, payload, "left_basis")))
  right_basis = tuple(map(int, _field(record, payload, "right_basis")))
  auxiliary_count = int(_field(
    record, payload, "auxiliary_count",
    _field(record, payload, "auxiliary_bits", 0),
  ))
  coefficients = tuple(map(int, record.get(
    "modular_coefficients", record["coefficients"]
  )))
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis,
  )
  zero_witnesses = []
  covered = set()
  minimum_invalid = None
  for original in itertools.product((0, 1), repeat=problem.n):
    valid = problem.is_valid(original)
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_count):
      energy = qubo_energy(coefficients, original, auxiliary)
      required = 0 if valid else 1
      if energy < required:
        raise AssertionError(
          f"energy-gap violation: valid={valid}, energy={energy}, "
          f"original={original}, auxiliary={auxiliary}"
        )
      if not valid:
        minimum_invalid = (
          energy if minimum_invalid is None else min(minimum_invalid, energy)
        )
      elif energy == 0:
        semantic = problem.residues(original)
        covered.add(semantic)
        zero_witnesses.append((semantic, original, auxiliary))
  missing = set(problem.semantic_groups()) - covered
  if missing:
    raise AssertionError(f"certificate misses semantics: {sorted(missing)}")
  entry = cache_entry(problem, coefficients, zero_witnesses)
  metrics = {
    "modulus": modulus,
    "target": target,
    "radix_variables": problem.n,
    "auxiliary_count": auxiliary_count,
    "total_variables": problem.n + auxiliary_count,
    "max_abs_coefficient": max(map(abs, coefficients), default=0),
    "nonzero": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
    "zero_states": len(zero_witnesses),
    "covered_semantics": len(covered),
    "minimum_invalid_energy": minimum_invalid,
  }
  return (modulus, target, False), entry, metrics


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  entries = load_modular_cache(args.output, missing_ok=True)
  reports = []
  for path in args.certificate:
    payload = json.loads(path.read_text(encoding="utf-8"))
    key, entry, metrics = verified_entry(payload)
    current = entries.get(key)
    accepted = current is None or cache_entry_score(entry) < cache_entry_score(
      current
    )
    if accepted:
      entries[key] = entry
    reports.append({"certificate": str(path), "accepted": accepted, **metrics})
  save_modular_cache(args.output, entries)
  print(json.dumps({
    "output": str(args.output),
    "entries": len(entries),
    "certificates": reports,
  }, indent=2))


if __name__ == "__main__":
  main()
