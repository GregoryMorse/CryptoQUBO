#!/usr/bin/env python3
"""Screen bounded expanded radices with bulk exact trade constraints.

The scan intentionally separates three increasingly expensive layers:

1. enumerate sorted gap-free radices whose weights sum to ``p - 1``;
2. compile every cancelling two-cycle pair and disjoint three-cube trade;
3. ask the exact coefficient oracle only for a codebook surviving layer two.

This is a basis-ranking tool, not a completeness proof over asymmetric basis
pairs.  Its output records timeouts and never interprets them as infeasibility.
"""

from __future__ import annotations

import argparse
from collections import Counter
import heapq
import itertools
import json
from pathlib import Path
import random
import time

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_modular_codebook_cegar import CodebookCegar


def gap_free_partitions(
    total: int,
    width: int,
    minimum: int = 1,
    prefix: tuple[int, ...] = (),
):
  """Yield sorted positive gap-free sequences of fixed sum and length."""
  if width == 0:
    if total == 0:
      yield prefix
    return
  for weight in range(minimum, total // width + 1):
    if weight > sum(prefix) + 1:
      break
    yield from gap_free_partitions(
      total - weight,
      width - 1,
      weight,
      prefix + (weight,),
    )


def representation_counts(
    modulus: int, basis: tuple[int, ...]
) -> tuple[int, ...]:
  counts = [0] * modulus
  for bits in itertools.product((0, 1), repeat=len(basis)):
    counts[sum(bit * weight for bit, weight in zip(bits, basis)) % modulus] += 1
  return tuple(counts)


def uniformity_score(modulus: int, basis: tuple[int, ...]) -> float:
  average = (1 << len(basis)) / modulus
  return sum(
    (count - average) ** 2
    for count in representation_counts(modulus, basis)
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--width", type=int, required=True)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument("--limit", type=int, default=20)
  parser.add_argument("--candidates-per-basis", type=int, default=1)
  parser.add_argument(
    "--canonical-policies",
    action="store_true",
    help=(
      "test the four deterministic representative policies with exact "
      "trade checks before using the coefficient oracle"
    ),
  )
  parser.add_argument("--timeout-per-basis", type=float, default=30.0)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--ordering", choices=("uniform", "random"), default="uniform"
  )
  parser.add_argument(
    "--paired",
    action="store_true",
    help="screen unordered asymmetric pairs rather than symmetric radices",
  )
  parser.add_argument(
    "--skip-trade-precompute",
    action="store_true",
    help=(
      "skip bulk zero-auxiliary trade compilation; useful for wider "
      "radices whose representative sets make exhaustive trade generation "
      "larger than a shallow coefficient screen"
    ),
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.limit < 1:
    raise ValueError("limit must be positive")
  if args.auxiliary_bits < 0:
    raise ValueError("auxiliary bits must be nonnegative")
  if args.canonical_policies and args.auxiliary_bits:
    raise ValueError("canonical policies currently support zero auxiliaries")
  if args.candidates_per_basis < 1:
    raise ValueError("candidates per basis must be positive")
  if args.timeout_per_basis <= 0:
    raise ValueError("timeout per basis must be positive")

  bases = tuple(gap_free_partitions(args.modulus - 1, args.width))
  score = {
    basis: uniformity_score(args.modulus, basis) for basis in bases
  }
  rng = random.Random(args.seed)
  if args.paired:
    total_candidates = len(bases) * (len(bases) + 1) // 2
    if args.ordering == "uniform":
      candidates = heapq.nsmallest(
        args.limit,
        itertools.combinations_with_replacement(bases, 2),
        key=lambda pair: (score[pair[0]] + score[pair[1]], pair),
      )
    else:
      selected_pairs: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
      while len(selected_pairs) < min(args.limit, total_candidates):
        first = rng.randrange(len(bases))
        second = rng.randrange(first, len(bases))
        selected_pairs.add((bases[first], bases[second]))
      candidates = tuple(selected_pairs)
  else:
    total_candidates = len(bases)
    ordered = list(bases)
    if args.ordering == "uniform":
      ordered.sort(key=lambda basis: (score[basis], basis))
    else:
      rng.shuffle(ordered)
    candidates = tuple((basis, basis) for basis in ordered[:args.limit])
  records = []
  for index, (left_basis, right_basis) in enumerate(candidates):
    started = time.monotonic()
    problem = ExistentialModularMultiplicationProblem(
      args.modulus, 1, left_basis, right_basis
    )
    solver = CodebookCegar(
      problem, auxiliary_bits=args.auxiliary_bits, seed=args.seed + index
    )
    pair_cycles = (
      solver.add_all_disjoint_two_cycle_clauses()
      if (
        not args.auxiliary_bits
        and not args.skip_trade_precompute
        and not args.canonical_policies
      ) else 0
    )
    subcubes = (
      solver.add_all_disjoint_subcube_clauses()
      if (
        not args.auxiliary_bits
        and not args.skip_trade_precompute
        and not args.canonical_policies
      ) else 0
    )
    elapsed = time.monotonic() - started
    remaining = args.timeout_per_basis - elapsed
    status = "unknown"
    supports: list[int] = []
    trade_obstructions: list[str] = []
    tested_codebooks = 0
    coefficients: tuple[float, ...] = ()
    try:
      policies = (
        (
          "lexicographic",
          "reverse_lexicographic",
          "minimum_hamming",
          "maximum_hamming",
        )
        if args.canonical_policies else (None,) * args.candidates_per_basis
      )
      for candidate, policy in enumerate(policies):
        remaining = args.timeout_per_basis - (time.monotonic() - started)
        if remaining <= 0:
          status = "timeout"
          break
        if policy is None:
          selected = solver.solve_master(
            index * args.candidates_per_basis + candidate, remaining
          )
        else:
          codebook = problem.canonical_codebook(policy)
          selected = tuple(
            solver.row_for_lifted[(codebook[semantic], ())]
            for semantic, _rows in solver.groups
          )
        if selected is None:
          status = (
            "small-trade-unsat" if not tested_codebooks else "master-unsat"
          )
          break
        tested_codebooks += 1
        if not args.auxiliary_bits:
          codebook = {
            solver.groups[group][0]: solver.lifted[row][0]
            for group, row in enumerate(selected)
          }
          trade = find_disjoint_cycle_trade(problem, codebook)
          trade_kind = "cycle"
          if trade is None:
            trade = find_disjoint_subcube_trade(problem, codebook)
            trade_kind = "subcube"
          if trade is not None:
            status = "trade"
            trade_obstructions.append(trade_kind)
            if policy is None:
              trade_groups = tuple(sorted({
                solver.group_for_row[solver.row_for_lifted[(row, ())]]
                for row in trade.zero_rows
              }))
              solver.clauses.append(tuple(
                selected[group]
                for group in trade_groups
                if len(solver.rows_by_group[group]) > 1
              ))
            continue
        support = solver.farkas_support(selected)
        if support is None:
          primal = solver.primal(selected)
          if primal.status != 0:
            raise RuntimeError(primal.message)
          coefficients = tuple(float(value) for value in primal.x)
          verified, message, _witnesses = (
            verify_existential_modular_multiplication_qubo(
              problem,
              coefficients,
              args.auxiliary_bits,
              tolerance=1e-6,
            )
          )
          if not verified:
            raise RuntimeError(message)
          status = "sat"
          break
        else:
          status = "farkas"
          supports.append(len(support))
          solver.clauses.append(tuple(
            selected[group]
            for group in support
            if len(solver.rows_by_group[group]) > 1
          ))
    except TimeoutError:
      status = "timeout"

    left_counts = representation_counts(args.modulus, left_basis)
    right_counts = representation_counts(args.modulus, right_basis)
    record = {
      "left_basis": left_basis,
      "right_basis": right_basis,
      "uniformity_score": score[left_basis] + score[right_basis],
      "left_representation_count_histogram": dict(sorted(
        Counter(left_counts).items()
      )),
      "right_representation_count_histogram": dict(sorted(
        Counter(right_counts).items()
      )),
      "pair_cycle_clauses": pair_cycles,
      "subcube_clauses": subcubes,
      "status": status,
      "tested_codebooks": tested_codebooks,
      "farkas_supports": supports,
      "trade_obstructions": trade_obstructions,
      "seconds": time.monotonic() - started,
      "coefficients": coefficients,
    }
    records.append(record)
    print(json.dumps({"index": index + 1, **record}), flush=True)
    if status == "sat":
      break

  payload = {
    "modulus": args.modulus,
    "target": 1,
    "width": args.width,
    "auxiliary_bits": args.auxiliary_bits,
    "enumerated_bases": len(bases),
    "enumerated_candidates": total_candidates,
    "screened_bases": len(records),
    "paired": args.paired,
    "ordering": args.ordering,
    "trade_precompute": (
      not args.skip_trade_precompute
      and not args.canonical_policies
      and not args.auxiliary_bits
    ),
    "canonical_policies": args.canonical_policies,
    "records": records,
  }
  if args.output:
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)
  print(json.dumps({
    "status": "sat" if records and records[-1]["status"] == "sat" else "open",
    "screened_bases": len(records),
    "enumerated_candidates": total_candidates,
  }), flush=True)


if __name__ == "__main__":
  main()
