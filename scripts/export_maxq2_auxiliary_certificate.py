#!/usr/bin/env python3
"""Verify and merge an auxiliary-allowed maxQ2 modular certificate."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache, save_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)
from scripts.generate_qubo_mod_cache import cache_entry, cache_entry_score


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2_aux.json"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  args = parser.parse_args()
  record = json.loads(args.certificate.read_text(encoding="utf-8"))
  if record.get("status") != "sat" or not record.get("verified"):
    raise ValueError("input is not a verified SAT certificate")
  coefficients = tuple(map(int, record["coefficients"]))
  if max(map(abs, coefficients)) > 2:
    raise ValueError("certificate is not maxQ2")
  auxiliary_count = int(record["auxiliary_count"])
  problem = ExistentialModularMultiplicationProblem(
    int(record["modulus"]), int(record.get("target", 1)),
    tuple(map(int, record["left_basis"])),
    tuple(map(int, record["right_basis"])),
  )
  zero_witnesses = []
  covered = set()
  minimum_invalid = None
  for original in itertools.product((0, 1), repeat=problem.n):
    valid = problem.is_valid(original)
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_count):
      energy = qubo_energy(coefficients, original, auxiliary)
      if energy < (0 if valid else 1):
        raise AssertionError("certificate violates the exact energy gap")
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

  key = (problem.modulus, problem.target, False)
  entry = cache_entry(problem, coefficients, zero_witnesses)
  entries = load_modular_cache(args.output, missing_ok=True)
  current = entries.get(key)
  if current is None or cache_entry_score(entry) < cache_entry_score(current):
    entries[key] = entry
  save_modular_cache(args.output, entries)
  print(json.dumps({
    "output": str(args.output),
    "modulus": problem.modulus,
    "target": problem.target,
    "radix_variables": problem.n,
    "auxiliary_count": auxiliary_count,
    "total_variables": problem.n + auxiliary_count,
    "max_abs_coefficient": max(map(abs, coefficients)),
    "nonzero": sum(value != 0 for value in coefficients),
    "l1": sum(map(abs, coefficients)),
    "zero_states": len(zero_witnesses),
    "covered_semantics": len(covered),
    "minimum_invalid_energy": minimum_invalid,
  }, indent=2))


if __name__ == "__main__":
  main()
