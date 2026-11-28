#!/usr/bin/env python3
"""Recover zero representatives directly from margin-master coefficients."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from analyze_quadratic_zero_rank import checksum_quotient_rows
from certify_checksum_quadratic_no_go import feature_matrix
from search_affine_checksum_codebook import modular_product_semantics
from search_rank_aware_checksum_codebooks import (
  combined_candidates,
  grouped_operand_words,
)
from solve_checksum_margin_master import augment_candidate


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("source", type=Path)
  parser.add_argument("master", type=Path)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  source = json.loads(args.source.read_text(encoding="utf-8"))
  master = json.loads(args.master.read_text(encoding="utf-8"))
  coefficients = np.asarray(master["coefficients"], dtype=float)
  source_rows = [
    tuple(map(int, witness["original"])) for witness in source["zero_witnesses"]
  ]
  _rows, metadata = checksum_quotient_rows(source, source_rows)
  quotient_width = int(metadata["checksum_quotient_width"])

  checksum = source["checksum"]
  checksum_coefficients = tuple(map(int, checksum["coefficients"]))
  left_width = len(source["left_basis"])
  q = int(checksum["prime"])
  left_groups = grouped_operand_words(
    source["left_basis"], checksum_coefficients[:left_width],
    int(source["modulus"]), q,
  )
  right_groups = grouped_operand_words(
    source["right_basis"], checksum_coefficients[left_width:],
    int(source["modulus"]), q,
  )

  witnesses = []
  minimum_energies = []
  for semantic in modular_product_semantics(
      int(source["modulus"]), int(source["target"])
  ):
    choices = []
    for original in combined_candidates(source, left_groups, right_groups, semantic):
      augmented = augment_candidate(source, original, quotient_width)
      if augmented is None:
        continue
      energy = float(feature_matrix([augmented])[0] @ coefficients)
      choices.append((abs(energy), energy, tuple(original)))
    if not choices:
      raise RuntimeError(f"no candidate for semantic {semantic}")
    absolute, energy, original = min(choices)
    minimum_energies.append(energy)
    witnesses.append({
      "semantic": list(semantic),
      "original": list(original),
      "auxiliary": [],
    })

  result = dict(source)
  result.update(master)
  result["left_basis"] = source["left_basis"]
  result["right_basis"] = source["right_basis"]
  result["original_bits"] = source["original_bits"]
  result["checksum"] = source["checksum"]
  result["zero_witnesses"] = witnesses
  result["coefficient_codebook_recovery"] = {
    "maximum_minimum_absolute_energy": float(
      np.max(np.abs(minimum_energies))
    ),
    "minimum_energies": minimum_energies,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
  print(json.dumps({
    "maximum_minimum_absolute_energy": result[
      "coefficient_codebook_recovery"
    ]["maximum_minimum_absolute_energy"],
  }, indent=2))


if __name__ == "__main__":
  main()
