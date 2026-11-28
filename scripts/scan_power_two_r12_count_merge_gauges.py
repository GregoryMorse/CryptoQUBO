#!/usr/bin/env python3
"""Exhaust the eight complete two-bit gauges for the r=12 count merge."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_array


SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from search_power_two_r12_count_merge import (
  INPUT_WIDTH,
  MERGED_INDICES,
  ORIGINAL_GATES,
  gate_values,
)


OUTPUT_WIDTH = len(ORIGINAL_GATES) - len(MERGED_INDICES) + 2
VARIABLES = INPUT_WIDTH + OUTPUT_WIDTH
FIRST, SECOND = np.triu_indices(VARIABLES, 1)


def features(rows) -> np.ndarray:
  rows = np.asarray(rows, dtype=np.int8)
  return np.concatenate((
    rows,
    rows[:, FIRST] * rows[:, SECOND],
    np.ones((len(rows), 1), dtype=np.int8),
  ), axis=1)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  inputs = tuple(itertools.product((0, 1), repeat=INPUT_WIDTH))
  records = []
  for first_weight in (16, 48):
    for constant in (0, 16, 32, 48):
      decoder = {
        (constant + first_weight * first + 32 * second) % 64:
          (first, second)
        for first, second in itertools.product((0, 1), repeat=2)
      }
      if len(decoder) != 4:
        raise AssertionError("count radix is not complete")
      valid = []
      for input_word in inputs:
        gates = gate_values(input_word)
        residue = 48 * sum(gates[index] for index in MERGED_INDICES) % 64
        outputs = (
          *(gates[index] for index in range(len(gates))
            if index not in MERGED_INDICES),
          *decoder[residue],
        )
        valid.append(input_word + outputs)
      equality = features(valid)
      wrong = []
      for row in valid:
        for output in range(INPUT_WIDTH, VARIABLES):
          corrupted = list(row)
          corrupted[output] ^= 1
          wrong.append(corrupted)
      inequality = features(wrong)
      result = linprog(
        np.zeros(equality.shape[1]),
        A_ub=-csr_array(inequality),
        b_ub=-np.ones(len(inequality)),
        A_eq=csr_array(equality),
        b_eq=np.zeros(len(equality)),
        bounds=(None, None),
        method="highs",
      )
      records.append({
        "first_weight_mod_64": first_weight,
        "second_weight_mod_64": 32,
        "constant_mod_64": constant,
        "valid_feature_rank": int(np.linalg.matrix_rank(equality)),
        "one_output_flip_rows": len(wrong),
        "status": "feasible" if result.success else "infeasible",
        "solver_status": int(result.status),
        "solver_message": result.message,
      })
  payload = {
    "format": "cryptoqubo.power-two-r12-count-merge-gauge-census.v1",
    "exponent": 12,
    "merged_original_indices": list(MERGED_INDICES),
    "gauges_tested": len(records),
    "feasible_gauges": sum(row["status"] == "feasible" for row in records),
    "subsystem": "all valid equalities plus every one-output-bit corruption",
    "records": records,
  }
  rendered = json.dumps(payload, indent=2) + "\n"
  print(rendered, end="")
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
  main()
