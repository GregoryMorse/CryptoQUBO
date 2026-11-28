#!/usr/bin/env python3
"""Export a cached complement leaf as a coefficient-polisher certificate."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import (
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_complement_modular_qubo import ComplementInvariantCegar


def coefficient_metrics(coefficients) -> dict[str, int]:
  values = tuple(coefficients)
  return {
    "maximum_absolute": max(map(abs, values), default=0),
    "l1": sum(map(abs, values)),
    "nonzero": sum(value != 0 for value in values),
  }


def export_cache_certificate(
    modulus: int,
    target: int,
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
) -> dict[str, object]:
  cache = load_modular_cache(cache_path)
  key = (int(modulus), int(target) % int(modulus), False)
  if key not in cache:
    raise ValueError(f"cache entry {key} is missing")
  entry = cache[key]
  if entry[4] or entry[7]:
    raise ValueError("only zero-auxiliary fixed-product leaves are supported")
  left_basis = tuple(map(int, entry[2]))
  right_basis = tuple(map(int, entry[3]))
  if len(left_basis) != len(right_basis):
    raise ValueError("cache leaf is not an equal-width complement problem")
  if sum(left_basis) % modulus or sum(right_basis) % modulus:
    raise ValueError("cache leaf does not realize simultaneous complement")

  coefficients = tuple(entry[6])
  solver = ComplementInvariantCegar(
    modulus,
    left_basis,
    right_basis,
    target=target,
    materialize_features=False,
  )
  selected = []
  for group, domain in enumerate(solver.domains):
    zero_options = []
    for option in sorted(domain):
      left, right = solver.option_for_id[option]
      row = (
        tuple((left >> bit) & 1 for bit in range(solver.width))
        + tuple((right >> bit) & 1 for bit in range(solver.width))
      )
      if qubo_energy(coefficients, row, ()) == 0:
        zero_options.append(option)
    if not zero_options:
      raise AssertionError(f"catalog QUBO has no zero in quotient group {group}")
    selected.append(zero_options[0])

  codebook = solver.complete_codebook(selected)
  if len(codebook) != len(solver.problem.semantic_groups()):
    raise AssertionError("exported codebook does not cover every semantic pair")
  verified, message, _witnesses = (
    verify_existential_modular_multiplication_qubo(
      solver.problem, coefficients, 0
    )
  )
  if not verified:
    raise AssertionError(f"cached QUBO failed exhaustive verification: {message}")
  return {
    "search": "exported-cache-complement-codebook",
    "status": "sat",
    "modulus": modulus,
    "target": target % modulus,
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "selected_options": selected,
    "coefficients": list(coefficients),
    "source_cache": cache_path.as_posix(),
    "coefficient_metrics": coefficient_metrics(coefficients),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = export_cache_certificate(
    args.modulus, args.target, cache_path=args.cache
  )
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8"
  )
  print(json.dumps({
    "modulus": result["modulus"],
    "target": result["target"],
    "metrics": result["coefficient_metrics"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
