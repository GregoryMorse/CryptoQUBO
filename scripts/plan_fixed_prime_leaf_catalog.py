#!/usr/bin/env python3
"""Plan the finite target-one prime-leaf table for CRT factorization."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

from sympy import primerange

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def consecutive_prime_cover(product_bits: int) -> tuple[tuple[int, ...], int]:
  """Return the shortest consecutive-prime prefix with product >= 2**bits."""
  if product_bits < 1:
    raise ValueError("product_bits must be positive")
  product = 1
  selected = []
  # Chebyshev's function is asymptotic to the limit, so 2*bits is a generous
  # deterministic ceiling for the small and medium tables considered here.
  for prime in primerange(2, max(16, 2 * product_bits + 2)):
    product *= int(prime)
    selected.append(int(prime))
    if product >= 1 << product_bits:
      return tuple(selected), product
  raise RuntimeError("prime enumeration ceiling did not cover the target")


def plan_catalog(
    product_bits: tuple[int, ...], cache_path: Path = DEFAULT_MODULAR_CACHE,
) -> dict:
  cache = load_modular_cache(cache_path)
  cached_unit_primes = {
    modulus for modulus, target, square in cache
    if not square and target == 1
  }
  records = []
  for bits in product_bits:
    primes, product = consecutive_prime_cover(bits)
    present = tuple(p for p in primes if p in cached_unit_primes)
    missing = tuple(p for p in primes if p not in cached_unit_primes)
    by_width = {}
    for prime in missing:
      by_width[str(prime.bit_length())] = (
        by_width.get(str(prime.bit_length()), 0) + 1
      )
    records.append({
      "product_bits": bits,
      "balanced_factor_bits": (bits + 1) // 2,
      "required_prime_count": len(primes),
      "maximum_required_prime": primes[-1],
      "covered_bits": math.log2(product),
      "cached_required_count": len(present),
      "missing_required_count": len(missing),
      "first_missing_prime": None if not missing else missing[0],
      "missing_by_prime_bit_width": by_width,
      "required_primes": list(primes),
      "missing_primes": list(missing),
    })

  consecutive = []
  product = 1
  for prime in primerange(2, max(cached_unit_primes, default=2) + 2):
    if prime not in cached_unit_primes:
      break
    consecutive.append(int(prime))
    product *= int(prime)
  return {
    "format": "cryptoqubo.fixed-prime-leaf-catalog-plan.v1",
    "cache": Path(cache_path).as_posix(),
    "leaf_contract": (
      "One exact target-one leaf per prime. Any nonzero target residue is "
      "obtained by a unit rescaling of one operand; a zero residue reveals "
      "a classical gcd factor and does not require a leaf."
    ),
    "selection_priority": [
      "total_variables",
      "maximum_absolute_coefficient",
      "nonzero_coefficients",
    ],
    "current_contiguous_prime_frontier": (
      None if not consecutive else consecutive[-1]
    ),
    "current_contiguous_prime_count": len(consecutive),
    "current_contiguous_coverage_bits": math.log2(product),
    "targets": records,
  }


def render_summary(payload: dict) -> str:
  lines = [
    "# Fixed target-one prime-leaf catalog plan (generated; do not edit)",
    (
      "# current consecutive frontier: p<="
      f"{payload['current_contiguous_prime_frontier']} "
      f"({payload['current_contiguous_prime_count']} primes, "
      f"{payload['current_contiguous_coverage_bits']:.3f} coverage bits)"
    ),
    "# bits factor_bits primes max_p cached missing missing_by_width",
  ]
  for record in payload["targets"]:
    widths = ",".join(
      f"{width}:{count}"
      for width, count in sorted(
        record["missing_by_prime_bit_width"].items(), key=lambda item: int(item[0])
      )
    )
    lines.append(
      f"bits={record['product_bits']} "
      f"factor_bits={record['balanced_factor_bits']} "
      f"primes={record['required_prime_count']} "
      f"max_p={record['maximum_required_prime']} "
      f"cached={record['cached_required_count']} "
      f"missing={record['missing_required_count']} "
      f"missing_by_width={widths}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--product-bits", type=int, nargs="+", default=(2048, 4096)
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--output", type=Path,
    default=Path("research_results/linear_leaf/fixed_prime_catalog_plan.json"),
  )
  args = parser.parse_args()
  payload = plan_catalog(tuple(args.product_bits), args.cache)
  output = args.output if args.output.is_absolute() else ROOT / args.output
  output.parent.mkdir(parents=True, exist_ok=True)
  output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  output.with_suffix(".txt").write_text(
    render_summary(payload), encoding="utf-8"
  )
  print(render_summary(payload), end="")


if __name__ == "__main__":
  main()
