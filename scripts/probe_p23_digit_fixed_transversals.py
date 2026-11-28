#!/usr/bin/env python3
"""Cheap fixed-transversal probes for redundant p=23 digit decoders."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
import random
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.probe_p23_digit_coordinate_qubos import MODULUS, decoder, relation
from scripts.scan_modular_basis_pair_catalog import (
  polish_coefficients,
  qubo_features,
  solve_pair,
  verify,
)


def word_rank(word: int, width: int, strategy: str, seed: int) -> tuple:
  weight = int(word).bit_count()
  if strategy == "lex":
    return (word,)
  if strategy == "reverse-lex":
    return (-word,)
  if strategy == "min-weight":
    return (weight, word)
  if strategy == "max-weight":
    return (-weight, word)
  if strategy == "balanced-weight":
    return (abs(2 * weight - width), word)
  if strategy == "random":
    return (random.Random(seed ^ (word * 0x9E3779B1)).random(), word)
  raise ValueError(strategy)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("encoding")
  parser.add_argument("--random-trials", type=int, default=8)
  parser.add_argument(
    "--asymmetric", action="store_true",
    help="use independent deterministic/random representative rules per side",
  )
  parser.add_argument("--relaxation-timeout", type=float, default=3.0)
  parser.add_argument("--integer-timeout", type=float, default=5.0)
  parser.add_argument("--polish-timeout", type=float, default=15.0)
  parser.add_argument("--seed", type=int, default=20260813)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  decoded, metadata = decoder(args.encoding)
  if metadata["kind"] != "total":
    raise ValueError("fixed-transversal probe expects a total decoder")
  width = int(metadata["width"])
  variable_count = 2 * width
  raw_words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((raw_words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  features = qubo_features(bits)
  valid_rows, full_groups = relation(decoded)
  words_by_residue = defaultdict(list)
  for word, residue in enumerate(decoded):
    words_by_residue[int(residue)].append(word)

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.start()
  base_strategies = [
    "lex", "reverse-lex", "min-weight", "max-weight", "balanced-weight",
    *("random" for _ in range(args.random_trials)),
  ]
  strategies = (
    [(left, right) for left in base_strategies[:5]
     for right in base_strategies[:5]]
    + [("random", "random") for _ in range(args.random_trials)]
    if args.asymmetric else [(strategy, strategy) for strategy in base_strategies]
  )
  records = []
  try:
    for trial, (left_strategy, right_strategy) in enumerate(strategies):
      trial_seed = args.seed + trial * 1009
      left_representatives = {}
      right_representatives = {}
      for residue in range(1, MODULUS):
        left_representatives[residue] = min(
          words_by_residue[residue],
          key=lambda word: word_rank(
            word, width, left_strategy, trial_seed + residue
          ),
        )
        right_representatives[residue] = min(
          words_by_residue[residue],
          key=lambda word: word_rank(
            word, width, right_strategy, trial_seed + 104729 + residue
          ),
        )
      singleton_groups = []
      for residue in range(1, MODULUS):
        inverse = pow(residue, -1, MODULUS)
        row = (
          left_representatives[residue]
          | (right_representatives[inverse] << width)
        )
        singleton_groups.append(np.asarray([row], dtype=np.int64))
      status, coefficients, rounds, seconds = solve_pair(
        env, features, valid_rows, singleton_groups, 2,
        args.relaxation_timeout, args.integer_timeout,
        0, 0, 2048, trial_seed, False,
      )
      polish = None
      if status == "sat":
        # Verify against the full existential fibers, not merely the selected
        # singleton constraints, before accepting the certificate.
        if not verify(features, valid_rows, full_groups, coefficients):
          raise AssertionError("fixed-transversal SAT failed full verification")
        coefficients, polish = polish_coefficients(
          env, features, valid_rows, full_groups, coefficients,
          2, args.polish_timeout, trial_seed,
        )
        if not verify(features, valid_rows, full_groups, coefficients):
          raise AssertionError("polished certificate failed full verification")
      record = {
        "trial": trial, "strategy": (
          f"{left_strategy}/{right_strategy}"
        ), "seed": trial_seed,
        "status": status, "rounds": rounds, "seconds": seconds,
        "left_representatives": left_representatives,
        "right_representatives": right_representatives,
        "coefficients": list(map(int, coefficients)) if coefficients is not None else [],
        "max_abs_coefficient": max(map(abs, coefficients), default=None) if coefficients is not None else None,
        "nonzero_coefficients": sum(value != 0 for value in coefficients) if coefficients is not None else None,
        "coefficient_l1": sum(map(abs, coefficients)) if coefficients is not None else None,
        "polish": polish,
      }
      records.append(record)
      print(json.dumps({key: record[key] for key in (
        "trial", "strategy", "status", "seconds", "max_abs_coefficient",
      )}), flush=True)
      if status == "sat":
        break
  finally:
    env.dispose()
  payload = {
    "format": "cryptoqubo.p23-digit-fixed-transversals.v1",
    "modulus": MODULUS, "target": 1, "encoding": args.encoding,
    **metadata, "variables_per_operand": width,
    "total_variables": variable_count, "trials": records,
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)


if __name__ == "__main__":
  main()
