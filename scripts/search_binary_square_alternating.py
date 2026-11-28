#!/usr/bin/env python3
"""Learn nonlocal width-six square auxiliaries by alternating latent LP."""

from __future__ import annotations

import argparse
import gc
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)
from sat_qubo.binary_square import (
  binary_square_auxiliary_columns,
  binary_square_relation_table,
)
from scripts.analyze_binary_square_schoolbook_collapse import (
  _structural_columns,
)
from scripts.search_binary_square_four_aux_structural import (
  _permutation,
  _scaffold_supports,
)


def _names(text: str) -> tuple[str, ...]:
  values = tuple(name.strip() for name in text.split(",") if name.strip())
  if len(values) != 2:
    raise argparse.ArgumentTypeError("exactly two seed coordinates are required")
  return values


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument(
    "--scaffold",
    choices=("known", "product-carry"),
    default="product-carry",
  )
  parser.add_argument(
    "--permutation",
    type=_permutation,
    default=(0, 3, 2, 1),
  )
  parser.add_argument(
    "--seed-coordinates",
    type=_names,
    default=("x2*x4", "carry_in[8].b0"),
  )
  parser.add_argument(
    "--random-codebook",
    action="store_true",
    help="start from a uniformly random four-bit label per valid square",
  )
  parser.add_argument("--time-limit", type=float, default=1800)
  parser.add_argument("--iterations", type=int, default=100)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch-size", type=int, default=4096)
  parser.add_argument("--separation-rounds", type=int, default=2)
  parser.add_argument("--perturb-groups", type=int, default=4)
  parser.add_argument("--top-k", type=int, default=4)
  parser.add_argument("--zero-label", type=int, default=0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()

  width = 6
  table = binary_square_relation_table(width)
  if args.random_codebook:
    initial_columns = None
  else:
    supports = _scaffold_supports(args.scaffold, args.permutation)
    scaffold = binary_square_auxiliary_columns(width, supports)
    bank = dict(_structural_columns(width, table))
    try:
      seeds = tuple(bank[name] for name in args.seed_coordinates)
    except KeyError as error:
      raise ValueError(
        f"unknown structural seed coordinate {error.args[0]!r}"
      ) from error
    initial_columns = (*scaffold, *seeds)
    del bank
    gc.collect()

  def report(event) -> None:
    print(json.dumps(event), flush=True)

  result = search_alternating_relation_qubo(
    table,
    3 * width,
    4,
    initial_auxiliary_truth_columns=initial_columns,
    time_limit=args.time_limit,
    maximum_iterations=args.iterations,
    initial_rows=args.initial_rows,
    separation_batch_size=args.separation_batch_size,
    separation_rounds_per_iteration=args.separation_rounds,
    perturb_groups=args.perturb_groups,
    top_k=args.top_k,
    zero_semantic_label=args.zero_label,
    seed=args.seed,
    threads=args.threads,
    progress=report,
  )
  output_bits = 2 * width
  recovered_supports = tuple(
    tuple(
      index >> output_bits
      for index, bit in enumerate(column)
      if bit and table[index]
    )
    for column in result.auxiliary_truth_columns
  )
  payload: dict[str, object] = {
    "relation": "unsigned-binary-square",
    "width": width,
    "construction": "alternating-latent-codebook-unit-invalid-margin-lp",
    "scaffold": "random" if args.random_codebook else args.scaffold,
    "permutation": args.permutation,
    "seed_coordinates": (
      () if args.random_codebook else args.seed_coordinates
    ),
    "random_seed": args.seed,
    "zero_semantic_label": args.zero_label,
    "status": result.status,
    "iterations": result.iterations,
    "active_rows": result.active_rows,
    "best_violation": result.best_violation,
    "seconds": result.elapsed,
    "message": result.message,
    "history": result.history,
    "candidate_supports": recovered_supports,
  }
  if result.encoding is not None and result.encoding.coefficients is not None:
    coefficients = result.encoding.coefficients
    payload["all_supports"] = recovered_supports
    payload["coefficients"] = coefficients
    payload["metrics"] = {
      "semantic_variables": 3 * width,
      "auxiliary_variables": 4,
      "total_variables": 3 * width + 4,
      "nonzero_coefficients": sum(value != 0 for value in coefficients),
      "maximum_absolute_coefficient": max(
        map(abs, coefficients), default=0
      ),
    }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(
    json.dumps(payload, indent=2) + "\n", encoding="utf-8"
  )
  print(args.output)


if __name__ == "__main__":
  main()
