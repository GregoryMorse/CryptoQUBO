#!/usr/bin/env python3
"""Compose exact ``xy = 1 (mod n)`` leaves from coprime catalog factors.

For ``n = product(m_i)`` with pairwise-coprime prime-power factors, each
factor radix is lifted by its CRT idempotent.  The operand word is the
concatenation of the independent factor words and the QUBO is the sum of the
factor QUBOs on disjoint coordinate blocks.  This is a solver-free exact
fallback for composite layers of the minimum-feasibility tree.

The construction is an upper bound, not a proof of minimum width.  A direct
tree search may subsequently replace it with a smaller certificate.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path
import sys
from typing import Mapping, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_cache import load_fixed_search_certificate


def prime_power_factors(value: int) -> tuple[int, ...]:
  """Return the pairwise-coprime prime-power factors of ``value``."""

  if value < 2:
    raise ValueError("modulus must be at least two")
  remaining = value
  factors: list[int] = []
  prime = 2
  while prime * prime <= remaining:
    if remaining % prime:
      prime += 1 if prime == 2 else 2
      continue
    power = 1
    while remaining % prime == 0:
      remaining //= prime
      power *= prime
    factors.append(power)
    prime += 1 if prime == 2 else 2
  if remaining > 1:
    factors.append(remaining)
  return tuple(factors)


def coefficient_terms(
    coefficients: Sequence[int], variable_count: int,
) -> tuple[int, list[int], dict[tuple[int, int], int]]:
  expected = 1 + variable_count + variable_count * (variable_count - 1) // 2
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients, got {len(coefficients)}")
  # Fixed-modular certificates use CryptoQUBO's standard zero-auxiliary
  # ordering: original linears, original pairs, then the constant.
  linear = list(map(int, coefficients[:variable_count]))
  pairs: dict[tuple[int, int], int] = {}
  position = variable_count
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      pairs[first, second] = int(coefficients[position])
      position += 1
  return int(coefficients[-1]), linear, pairs


def terms_coefficient_vector(
    constant: int,
    linear: Sequence[int],
    pairs: Mapping[tuple[int, int], int],
) -> list[int]:
  return [
    *map(int, linear),
    *(
      int(pairs.get((first, second), 0))
      for first in range(len(linear))
      for second in range(first + 1, len(linear))
    ),
    int(constant),
  ]


def compose_crt_leaf(
    modulus: int,
    factor_entries: Sequence[Mapping],
) -> dict:
  """Return a standalone exact certificate composed from factor entries."""

  factors = tuple(int(entry["modulus"]) for entry in factor_entries)
  product = 1
  for factor in factors:
    product *= factor
  if product != modulus or len(factors) < 2:
    raise ValueError("entries must be the nontrivial coprime factors of modulus")
  for index, factor in enumerate(factors):
    if any(math.gcd(factor, other) != 1 for other in factors[index + 1:]):
      raise ValueError("factor entries must be pairwise coprime prime powers")
  if any(entry.get("relation") != "fixed_product"
         or int(entry.get("target", -1)) % int(entry["modulus"]) != 1
         for entry in factor_entries):
    raise ValueError("only target-one fixed-product leaves can be composed")
  if any(entry.get("auxiliary_one_sets") for entry in factor_entries):
    raise ValueError("CRT composition currently requires zero-auxiliary leaves")

  left_widths = [len(entry["left_basis"]) for entry in factor_entries]
  right_widths = [len(entry["right_basis"]) for entry in factor_entries]
  total_left = sum(left_widths)
  total_right = sum(right_widths)
  total_variables = total_left + total_right
  left_offsets: list[int] = []
  right_offsets: list[int] = []
  running = 0
  for width in left_widths:
    left_offsets.append(running)
    running += width
  running = 0
  for width in right_widths:
    right_offsets.append(running)
    running += width

  left_basis: list[int] = []
  right_basis: list[int] = []
  constant = 0
  linear = [0] * total_variables
  pairs: dict[tuple[int, int], int] = {}
  provenance = []
  for block, entry in enumerate(factor_entries):
    factor = factors[block]
    cofactor = modulus // factor
    idempotent = (cofactor * pow(cofactor, -1, factor)) % modulus
    left_basis.extend(
      (idempotent * int(weight)) % modulus
      for weight in entry["left_basis"]
    )
    right_basis.extend(
      (idempotent * int(weight)) % modulus
      for weight in entry["right_basis"]
    )
    local_left = left_widths[block]
    local_right = right_widths[block]
    local_count = local_left + local_right
    local_constant, local_linear, local_pairs = coefficient_terms(
      entry["coefficients"], local_count,
    )
    mapping = [
      *(left_offsets[block] + index for index in range(local_left)),
      *(
        total_left + right_offsets[block] + index
        for index in range(local_right)
      ),
    ]
    constant += local_constant
    for local, global_index in enumerate(mapping):
      linear[global_index] += local_linear[local]
    for (first, second), value in local_pairs.items():
      global_pair = tuple(sorted((mapping[first], mapping[second])))
      pairs[global_pair] = pairs.get(global_pair, 0) + value
    provenance.append({
      "modulus": factor,
      "crt_idempotent": idempotent,
      "left_basis": list(entry["left_basis"]),
      "right_basis": list(entry["right_basis"]),
    })

  certificate = {
    "format": "cryptoqubo.crt-composed-fixed-leaf.v1",
    "status": "sat",
    "relation": "fixed_product",
    "modulus": modulus,
    "target": 1,
    "left_basis": left_basis,
    "right_basis": right_basis,
    "auxiliary_bits": 0,
    "coefficients": terms_coefficient_vector(constant, linear, pairs),
    "construction": "coprime_crt_block_sum",
    "factor_blocks": provenance,
  }
  imported = load_fixed_search_certificate(certificate)
  if (modulus, 1, False) not in imported:
    raise AssertionError("composed certificate did not pass exhaustive verification")
  certificate["verified"] = True
  certificate["total_variables"] = total_variables
  certificate["max_abs_coefficient"] = max(
    map(abs, certificate["coefficients"]), default=0,
  )
  certificate["max_abs_physical_coefficient"] = max(
    map(abs, certificate["coefficients"][:-1]), default=0,
  )
  certificate["nonzero_coefficients"] = sum(
    value != 0 for value in certificate["coefficients"]
  )
  return certificate


def catalog_target_one_entries(path: Path) -> dict[int, Mapping]:
  payload = json.loads(path.read_text(encoding="utf-8"))
  entries: dict[int, Mapping] = {}
  for entry in payload["entries"]:
    if entry.get("relation") != "fixed_product" or entry.get("target") != 1:
      continue
    if entry.get("auxiliary_one_sets"):
      continue
    modulus = int(entry["modulus"])
    current = entries.get(modulus)
    score = (
      len(entry["left_basis"]) + len(entry["right_basis"]),
      max(map(abs, entry["coefficients"]), default=0),
      sum(value != 0 for value in entry["coefficients"]),
    )
    if current is None:
      entries[modulus] = entry
    else:
      current_score = (
        len(current["left_basis"]) + len(current["right_basis"]),
        max(map(abs, current["coefficients"]), default=0),
        sum(value != 0 for value in current["coefficients"]),
      )
      if score < current_score:
        entries[modulus] = entry
  return entries


def _compose_job(job: tuple[int, tuple[Mapping, ...]]) -> dict:
  modulus, entries = job
  return compose_crt_leaf(modulus, entries)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum", type=int, default=2)
  parser.add_argument("--maximum", type=int, default=128)
  parser.add_argument(
    "--catalog", type=Path,
    default=ROOT / "sat_qubo/data/qubo_mod_n_eq_k.json",
  )
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--workers", type=int, default=1)
  args = parser.parse_args()
  entries = catalog_target_one_entries(args.catalog)
  jobs: list[tuple[int, tuple[Mapping, ...]]] = []
  missing = []
  for modulus in range(args.minimum, args.maximum + 1):
    factors = prime_power_factors(modulus)
    if len(factors) < 2:
      continue
    if any(factor not in entries for factor in factors):
      missing.append({"modulus": modulus, "factors": list(factors)})
      continue
    jobs.append((modulus, tuple(entries[factor] for factor in factors)))
  if args.workers > 1:
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
      records = list(executor.map(_compose_job, jobs))
  else:
    records = [_compose_job(job) for job in jobs]
  payload = {
    "format": "cryptoqubo.crt-composed-fixed-leaf-catalog.v1",
    "source_catalog": str(args.catalog),
    "minimum": args.minimum,
    "maximum": args.maximum,
    "records": records,
    "missing": missing,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "composed": len(records), "missing": missing,
    "maximum_variables": max(
      (record["total_variables"] for record in records), default=0,
    ),
  }, indent=2))


if __name__ == "__main__":
  main()
