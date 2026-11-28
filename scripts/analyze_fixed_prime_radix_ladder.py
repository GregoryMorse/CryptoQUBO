#!/usr/bin/env python3
"""Measure radix-ladder patterns in the fixed target-one prime catalog.

This is deliberately descriptive.  A trend in radix coordinates is useful
for ordering the next exact searches, but it is not a feasibility certificate
and is not promoted to a construction rule by this analysis.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from sympy import isprime, primerange

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def leading_ones(basis: tuple[int, ...]) -> int:
  count = 0
  for weight in basis:
    if int(weight) != 1:
      break
    count += 1
  return count


def band_position(prime: int) -> tuple[int, int, int]:
  # Number of ordinary binary coordinates required for residues 0..p-1.
  width = (prime - 1).bit_length()
  band = tuple(map(int, primerange((1 << (width - 1)) + 1, (1 << width) + 1)))
  return width, band.index(prime), len(band)


def analyze(cache_path: Path) -> dict:
  cache = load_modular_cache(cache_path)
  records = []
  for (modulus, target, square), entry in sorted(cache.items()):
    if square or target != 1 or not isprime(modulus):
      continue
    left = tuple(map(int, entry[2]))
    right = tuple(map(int, entry[3]))
    width, rank, band_size = band_position(modulus)
    coefficients = tuple(map(int, entry[6]))
    records.append({
      "prime": modulus,
      "bit_width": width,
      "band_rank": rank,
      "band_prime_count": band_size,
      "band_fraction": rank / max(1, band_size - 1),
      "left_basis": list(left),
      "right_basis": list(right),
      "symmetric_radix": left == right,
      "left_radix_width": len(left),
      "right_radix_width": len(right),
      "visible_variables": int(entry[0]) + int(entry[1]),
      "binary_visible_baseline": 2 * width,
      "visible_redundancy": int(entry[0]) + int(entry[1]) - 2 * width,
      "left_leading_ones": leading_ones(left),
      "right_leading_ones": leading_ones(right),
      "left_tail": list(left[leading_ones(left):]),
      "left_adjacent_doubling_residuals": [
        left[index] - 2 * left[index - 1]
        for index in range(1, len(left))
      ],
      "maximum_absolute_coefficient": max(map(abs, coefficients), default=0),
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "auxiliary_bits": len(entry[7]),
    })

  bands = []
  for width in sorted({record["bit_width"] for record in records}):
    selected = [record for record in records if record["bit_width"] == width]
    sequence = [record["left_leading_ones"] for record in selected]
    bands.append({
      "bit_width": width,
      "observed_primes": [record["prime"] for record in selected],
      "left_leading_ones": sequence,
      "monotone_nondecreasing": all(
        first <= second for first, second in zip(sequence, sequence[1:])
      ),
      "complete_band_prefix": all(
        record["band_rank"] == index for index, record in enumerate(selected)
      ),
    })

  forward_paths = [
    ROOT / "research_results/fixed_modular_qubo/mod83_core_closure29.json",
    *(ROOT / "research_results/fixed_modular_qubo/mod83_branch29_20260802").glob(
      "branch*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p89_maxleading_w9_20260802").glob(
      "candidate*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p89_maxleading_w9_unrestricted_20260802").glob(
      "candidate*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p89_branch12_free_20260802").glob(
      "branch*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p73_maxleading_w8_20260803").glob(
      "candidate*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p79_maxleading_w8_20260803").glob(
      "candidate*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p73_branch12_w8_20260803").glob(
      "branch*.json"
    ),
    *(ROOT / "research_results/fixed_modular_qubo/p79_branch12_w8_20260803").glob(
      "branch*.json"
    ),
  ]
  forward = []
  for path in forward_paths:
    if not path.exists():
      continue
    candidate = json.loads(path.read_text(encoding="utf-8"))
    if int(candidate.get("modulus", -1)) not in {73, 79, 83, 89} or not candidate.get("coefficients"):
      continue
    basis = tuple(map(int, candidate["left_basis"]))
    forward.append({
      "path": path.relative_to(ROOT).as_posix(),
      "prime": int(candidate["modulus"]),
      "status": candidate.get("status"),
      "operand_swap_symmetry": bool(
        candidate.get("operand_swap_symmetry", False)
      ),
      "left_basis": list(basis),
      "leading_ones": leading_ones(basis),
      "active_semantics": candidate.get("active_semantic_count"),
      "closure_size": candidate.get("closure_size"),
      "maximum_absolute_coefficient": max(
        map(abs, candidate.get("coefficients", ())), default=None
      ),
    })

  return {
    "format": "cryptoqubo.fixed-prime-radix-ladder.v1",
    "cache": cache_path.as_posix(),
    "records": records,
    "bands": bands,
    "forward_partial_candidates": forward,
    "conclusions": [
      (
        "Leading-one counts are nondecreasing inside every currently "
        "observed complete prime-band prefix from six bits onward."
      ),
      (
        "The p=83 partial exact certificates use five leading ones, "
        "consistent with the seven-bit prefix but not a full-leaf proof."
      ),
      (
        "Leading-one count alone does not determine tail weights, radix "
        "width, QUBO feasibility, coefficient range, or state width."
      ),
      (
        "Use this family as a candidate-ordering prior; admit catalog rows "
        "only after exact projected-zero-set verification."
      ),
    ],
  }


def render(payload: dict) -> str:
  lines = [
    "# Fixed target-one prime radix ladder (generated; descriptive only)",
    "# p bits rank/band radix_width extra lead1 symmetric aux max|Q| L",
  ]
  for record in payload["records"]:
    lines.append(
      f"p={record['prime']} bits={record['bit_width']} "
      f"rank={record['band_rank']}/{record['band_prime_count']} "
      f"width={record['left_radix_width']} "
      f"extra={record['visible_redundancy']} "
      f"lead1={record['left_leading_ones']} "
      f"symmetric={str(record['symmetric_radix']).lower()} "
      f"aux={record['auxiliary_bits']} "
      f"max|Q|={record['maximum_absolute_coefficient']} "
      f"L=({','.join(map(str, record['left_basis']))})"
    )
  lines.append("# within-band leading-one sequences")
  for band in payload["bands"]:
    if band["bit_width"] < 5:
      continue
    lines.append(
      f"bits={band['bit_width']} primes={band['observed_primes']} "
      f"lead1={band['left_leading_ones']} "
      f"monotone={str(band['monotone_nondecreasing']).lower()} "
      f"complete_prefix={str(band['complete_band_prefix']).lower()}"
    )
  for candidate in payload["forward_partial_candidates"]:
    lines.append(
      f"p={candidate['prime']} partial status={candidate['status']} "
      f"swap={str(candidate['operand_swap_symmetry']).lower()} "
      f"lead1={candidate['leading_ones']} "
      f"active={candidate['active_semantics']} "
      f"closure={candidate['closure_size']} "
      f"max|Q|={candidate['maximum_absolute_coefficient']} "
      f"L=({','.join(map(str, candidate['left_basis']))}) "
      f"source={candidate['path']}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--output", type=Path,
    default=Path("research_results/linear_leaf/fixed_prime_radix_ladder.json"),
  )
  args = parser.parse_args()
  payload = analyze(args.cache)
  output = args.output if args.output.is_absolute() else ROOT / args.output
  output.parent.mkdir(parents=True, exist_ok=True)
  output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  output.with_suffix(".txt").write_text(render(payload), encoding="utf-8")
  print(render(payload), end="")


if __name__ == "__main__":
  main()
