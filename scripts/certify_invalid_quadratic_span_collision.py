#!/usr/bin/env python3
"""Exactly certify an invalid row in a codebook's quadratic row span."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from sympy.polys.matrices import DomainMatrix

from analyze_quadratic_zero_rank import checksum_quotient_rows, load_zero_rows
from certify_checksum_quadratic_no_go import feature_matrix, semantic_value


def exact_rank(rows):
  matrix = feature_matrix(rows)
  domain_matrix = DomainMatrix.from_list_sympy(
    matrix.shape[0], matrix.shape[1], matrix.tolist()
  )
  return domain_matrix.rank()


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("certificate", type=Path)
  parser.add_argument("probe", type=Path)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  payload, original_rows, _semantics = load_zero_rows(args.certificate)
  selected_rows, augmentation = checksum_quotient_rows(payload, original_rows)
  probe = json.loads(args.probe.read_text(encoding="utf-8"))
  collision = tuple(map(int, probe["first_sampled_collision_row"]))
  if len(collision) != len(selected_rows[0]):
    raise ValueError("collision row width does not match augmented codebook")

  original_count = int(payload["original_bits"])
  original = collision[:original_count]
  left_width = len(payload["left_basis"])
  left = semantic_value(
    original[:left_width], payload["left_basis"], int(payload["modulus"])
  )
  right = semantic_value(
    original[left_width:], payload["right_basis"], int(payload["modulus"])
  )
  product = left * right % int(payload["modulus"])
  invalid = product != int(payload["target"])
  if not invalid:
    raise ValueError("probe collision is not semantically invalid")

  selected_rank = exact_rank(selected_rows)
  augmented_rank = exact_rank(selected_rows + [collision])
  collision_exact = selected_rank == augmented_rank
  result = {
    "format": "invalid-quadratic-span-collision-v1",
    "certificate": str(args.certificate),
    "probe": str(args.probe),
    "modulus": payload["modulus"],
    "target": payload["target"],
    "total_variables": len(collision),
    "quadratic_feature_count": 1 + len(collision) * (len(collision) + 1) // 2,
    "selected_witness_count": len(selected_rows),
    "selected_exact_rational_rank": selected_rank,
    "selected_plus_invalid_exact_rational_rank": augmented_rank,
    "invalid_row_in_selected_quadratic_span": collision_exact,
    "invalid_witness": {
      "row": list(collision),
      "semantic": [left, right],
      "product_residue": product,
    },
    "checksum_quotient": augmentation,
    "no_positive_gap_qubo": collision_exact,
    "conclusion": (
      "Every quadratic that vanishes on the selected valid witnesses also "
      "vanishes on this invalid row, so this fixed augmented codebook has no "
      "positive-gap QUBO."
      if collision_exact else
      "The proposed invalid row is not in the exact rational quadratic span."
    ),
  }
  rendered = json.dumps(result, indent=2)
  print(rendered)
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
  main()
