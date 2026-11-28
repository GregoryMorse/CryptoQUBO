#!/usr/bin/env python3
"""Uniformly sample lifted codebooks and test exact checksum-graph feasibility."""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
  sys.path.insert(0, str(SCRIPTS))

from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from search_modular_codebook_cegar import CodebookCegar


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--samples", type=int, default=500)
  parser.add_argument("--seed", type=int, default=41800)
  parser.add_argument("--checkpoint-every", type=int, default=50)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  right_basis = args.right_basis or args.left_basis
  problem = ExistentialModularMultiplicationProblem(
    args.modulus, args.target, args.left_basis, right_basis
  )
  quotient_width = max(1, (problem.n // 2).bit_length())
  auxiliary_bits = quotient_width + 1

  def auxiliary(original):
    quotient, remainder = divmod(sum(original), 2)
    return tuple(
      (quotient >> bit) & 1 for bit in range(quotient_width)
    ) + (remainder,)

  semantic_groups = problem.semantic_groups()
  lifted_groups = {
    semantic: tuple((tuple(original), auxiliary(original)) for original in rows)
    for semantic, rows in semantic_groups.items()
  }
  graph_rows = tuple(
    (tuple(original), auxiliary(original))
    for original in itertools.product((0, 1), repeat=problem.n)
  )
  codebook = CodebookCegar(
    problem,
    auxiliary_bits=auxiliary_bits,
    candidate_lifted_groups=lifted_groups,
    global_lifted_rows=graph_rows,
    seed=args.seed,
  )
  rng = np.random.default_rng(args.seed)
  started = time.time()
  tested = 0
  feasible = []
  indeterminate = 0
  runtimes = []

  def write() -> None:
    result = {
      "format": "cryptoqubo.remainder-state-uniform-graph-sample.v1",
      "modulus": problem.modulus,
      "target": problem.target,
      "left_basis": list(problem.left_basis),
      "right_basis": list(problem.right_basis),
      "seed": args.seed,
      "requested_samples": args.samples,
      "tested_samples": tested,
      "graph_feasible_samples": len(feasible),
      "indeterminate_samples": indeterminate,
      "runtime_seconds": time.time() - started,
      "mean_oracle_seconds": (
        sum(runtimes) / len(runtimes) if runtimes else None
      ),
      "feasible_witnesses": feasible,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

  for sample in range(1, args.samples + 1):
    selected = tuple(
      rows[int(rng.integers(0, len(rows)))]
      for rows in codebook.rows_by_group
    )
    oracle_started = time.time()
    primal = codebook.primal(selected)
    runtimes.append(time.time() - oracle_started)
    tested = sample
    if primal.status == 0:
      selected_features = codebook.feature_matrix[list(selected)]
      energies = np.asarray(codebook.feature_matrix @ primal.x).reshape(-1)
      feasible.append({
        "sample": sample,
        "minimum_invalid_energy": float(np.min(
          energies[codebook.margin > 0]
        )),
        "minimum_valid_energy": float(np.min(
          energies[codebook.margin == 0]
        )),
        "selected_max_abs_energy": float(np.max(np.abs(
          selected_features @ primal.x
        ))),
        "zero_witnesses": [{
          "semantic": list(semantic),
          "original": list(codebook.lifted[row][0]),
          "auxiliary": list(codebook.lifted[row][1]),
        } for (semantic, _rows), row in zip(codebook.groups, selected)],
        "coefficients_flat_order": list(map(float, primal.x)),
      })
    elif primal.status != 2:
      support = codebook.farkas_support(selected)
      if support is None:
        indeterminate += 1
    if sample % args.checkpoint_every == 0:
      write()
  write()
  print(json.dumps({
    "tested_samples": tested,
    "graph_feasible_samples": len(feasible),
    "indeterminate_samples": indeterminate,
    "runtime_seconds": time.time() - started,
  }, indent=2))


if __name__ == "__main__":
  main()
