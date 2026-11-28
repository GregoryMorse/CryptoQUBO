#!/usr/bin/env python3
"""Reconstruct exact rational certificates for scan Farkas exceptions."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  exact_modular_qubo_farkas_certificate,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
)


POLICIES = (
  "lexicographic",
  "reverse_lexicographic",
  "minimum_hamming",
  "maximum_hamming",
)


def rational(value: Fraction) -> tuple[int, int]:
  return value.numerator, value.denominator


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("scan", type=Path)
  parser.add_argument("output", type=Path)
  args = parser.parse_args()
  scan = json.loads(args.scan.read_text(encoding="utf-8"))
  if not scan.get("canonical_policies"):
    raise ValueError("input must be a canonical-policy scan")
  if scan.get("auxiliary_bits"):
    raise ValueError("exactifier currently supports zero auxiliaries")

  certificates = []
  modulus = int(scan["modulus"])
  target = int(scan["target"])
  for index, record in enumerate(scan["records"], 1):
    if not record.get("farkas_supports"):
      continue
    left_basis = tuple(record["left_basis"])
    right_basis = tuple(record["right_basis"])
    problem = ExistentialModularMultiplicationProblem(
      modulus, target, left_basis, right_basis
    )
    for policy in POLICIES:
      codebook = problem.canonical_codebook(policy)
      if (
        find_disjoint_cycle_trade(problem, codebook) is not None
        or find_disjoint_subcube_trade(problem, codebook) is not None
      ):
        continue
      certificate = exact_modular_qubo_farkas_certificate(
        problem, tuple((row, ()) for row in codebook.values())
      )
      if certificate is None:
        raise RuntimeError(
          f"could not exactify basis {left_basis}, policy {policy}"
        )
      certificates.append({
        "scan_record": index,
        "left_basis": left_basis,
        "right_basis": right_basis,
        "policy": policy,
        "lower_rows": [
          {
            "original": original,
            "auxiliary": auxiliary,
            "weight": rational(weight),
          }
          for original, auxiliary, weight in certificate.lower_rows
        ],
        "zero_rows": [
          {
            "original": original,
            "auxiliary": auxiliary,
            "weight": rational(weight),
          }
          for original, auxiliary, weight in certificate.zero_rows
        ],
        "contradiction": rational(certificate.contradiction),
      })

  payload = {
    "source": args.scan.name,
    "modulus": modulus,
    "target": target,
    "certificate_count": len(certificates),
    "certificates": certificates,
  }
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    "status": "exact",
    "certificates": len(certificates),
  }))


if __name__ == "__main__":
  main()
