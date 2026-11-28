#!/usr/bin/env python3
"""LP-filter then solve radix pairs with the legacy one-shot ideal-QUBO MILP."""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import (
  find_valid_bases,
  get_qubo_unenc_solve,
  shuffle_coeffs,
)
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
)


def verify(problem, coefficients):
  groups = problem.semantic_groups()
  valid = {row for rows in groups.values() for row in rows}
  for row_index in range(1 << problem.n):
    row = tuple(
      (row_index >> (problem.n - 1 - index)) & 1
      for index in range(problem.n)
    )
    energy = qubo_energy(coefficients, row, ())
    if row in valid:
      if energy < 0:
        return False
    elif energy < 1:
      return False
  return all(
    any(qubo_energy(coefficients, row, ()) == 0 for row in rows)
    for rows in groups.values()
  )


def build_relation(problem):
  split = len(problem.left_basis)

  def relation(*row):
    left = sum(bit * weight for bit, weight in zip(
      row[:split], problem.left_basis
    )) % problem.modulus
    right = sum(bit * weight for bit, weight in zip(
      row[split:], problem.right_basis
    )) % problem.modulus
    return None if left * right % problem.modulus == problem.target else False

  groups = problem.semantic_groups()
  group_ids = {semantic: index for index, semantic in enumerate(sorted(groups))}
  mintermgroups = {
    row: group_ids[semantic]
    for semantic, rows in groups.items()
    for row in rows
  }
  return relation, mintermgroups


def select_family(bases, modulus, family):
  if family == "boundary":
    return [basis for basis in bases if sum(basis) in (modulus - 1, modulus)]
  if family == "near-boundary":
    return [
      basis for basis in bases
      if sum(basis) in (modulus - 1, modulus, modulus + 1)
    ]
  if family == "sum-modulus":
    return [basis for basis in bases if sum(basis) == modulus]
  return bases


def spread_duplicates(basis):
  """Place one copy of each weight first and redundant copies afterward."""
  counts = Counter(basis)
  distinct = tuple(sorted(counts))
  return distinct + tuple(
    weight for weight in distinct for _ in range(counts[weight] - 1)
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument(
    "--left-bases-json", type=Path,
    help="optional JSON list of explicit left bases (bypasses enumeration)",
  )
  parser.add_argument(
    "--right-bases-json", type=Path,
    help="optional JSON list of explicit right bases (bypasses enumeration)",
  )
  parser.add_argument(
    "--left-family", choices=(
      "all", "boundary", "near-boundary", "sum-modulus"
    ), default="all",
  )
  parser.add_argument(
    "--right-family", choices=(
      "all", "boundary", "near-boundary", "sum-modulus"
    ),
    default="boundary",
  )
  parser.add_argument("--coefficient-bound", type=int)
  parser.add_argument("--lp-timeout", type=float, default=2.0)
  parser.add_argument("--integer-timeout", type=float, default=30.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--shards", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--start-index", type=int, default=0)
  parser.add_argument("--stop-index", type=int)
  parser.add_argument(
    "--max-sat", type=int,
    help="stop this shard after emitting this many verified certificates",
  )
  parser.add_argument(
    "--max-processed", type=int,
    help="stop this shard after this many newly processed pairs",
  )
  parser.add_argument("--resume", action="store_true")
  parser.add_argument("--spread-duplicates", action="store_true")
  parser.add_argument("--output-prefix", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.shard_index < args.shards:
    parser.error("invalid shard index")

  if args.left_bases_json is not None:
    left_bases = [
      tuple(map(int, basis))
      for basis in json.loads(args.left_bases_json.read_text(encoding="utf-8"))
    ]
    if any(len(basis) != args.left_width for basis in left_bases):
      parser.error("a left JSON basis has the wrong width")
  else:
    left_bases = list(find_valid_bases(
      args.modulus, args.left_width, nowrap=True
    ))
    left_bases = select_family(left_bases, args.modulus, args.left_family)
  if args.right_bases_json is not None:
    right_bases = [
      tuple(map(int, basis))
      for basis in json.loads(args.right_bases_json.read_text(encoding="utf-8"))
    ]
    if any(len(basis) != args.right_width for basis in right_bases):
      parser.error("a right JSON basis has the wrong width")
  else:
    right_bases = list(find_valid_bases(
      args.modulus, args.right_width, nowrap=True
    ))
    right_bases = select_family(right_bases, args.modulus, args.right_family)
  if args.spread_duplicates:
    left_bases = [spread_duplicates(basis) for basis in left_bases]
    right_bases = [spread_duplicates(basis) for basis in right_bases]

  path = args.output_prefix.with_suffix(".jsonl")
  summary_path = args.output_prefix.with_suffix(".summary.json")
  path.parent.mkdir(parents=True, exist_ok=True)
  completed = set()
  if args.resume and path.exists():
    for line in path.read_text(encoding="utf-8").splitlines():
      if line.strip():
        completed.add(int(json.loads(line)["pair_index"]))
  else:
    path.write_text("", encoding="utf-8")

  counts = {"relaxation_infeasible": 0, "integer_infeasible": 0,
            "unknown": 0, "sat": 0}
  started = time.monotonic()
  processed = 0
  pair_count = len(left_bases) * len(right_bases)
  with path.open("a", encoding="utf-8") as stream:
    for left_index, left_basis in enumerate(left_bases):
      for right_index, right_basis in enumerate(right_bases):
        if args.max_sat is not None and counts["sat"] >= args.max_sat:
          break
        if args.max_processed is not None and processed >= args.max_processed:
          break
        pair_index = left_index * len(right_bases) + right_index
        if pair_index < args.start_index:
          continue
        if args.stop_index is not None and pair_index >= args.stop_index:
          continue
        if pair_index % args.shards != args.shard_index or pair_index in completed:
          continue
        problem = ExistentialModularMultiplicationProblem(
          args.modulus, args.target, left_basis, right_basis,
          # A target-one leaf only needs representatives of the unit fibers;
          # every emitted QUBO is still exhaustively verified below.
          _coverage_proved=True,
        )
        relation, groups = build_relation(problem)
        pair_started = time.monotonic()
        relaxation = get_qubo_unenc_solve(
          relation, problem.n, 0, nomin=True, mtermgroups=groups,
          coefficient_bound=args.coefficient_bound,
          timeout=args.lp_timeout, threads=args.threads,
          relax_integrality=True, status_only=True, msg=False,
        )
        coefficients = ()
        if relaxation == "infeasible":
          status = "relaxation_infeasible"
        else:
          # A relaxation timeout is not a rejection.  Fall through to the
          # integer one-shot model; only proved LP infeasibility may prune.
          raw, integer_status = get_qubo_unenc_solve(
            relation, problem.n, 0, nomin=True, mtermgroups=groups,
            coefficient_bound=args.coefficient_bound,
            timeout=args.integer_timeout, threads=args.threads,
            return_status=True, msg=False,
          )
          if raw is not None:
            coefficients = tuple(shuffle_coeffs(raw[0], problem.n, 0))
            if not verify(problem, coefficients):
              raise AssertionError("legacy one-shot certificate failed verification")
            status = "sat"
          elif integer_status == "infeasible":
            status = "integer_infeasible"
          else:
            status = "unknown"
        counts[status] += 1
        processed += 1
        record = {
          "modulus": args.modulus,
          "target": args.target,
          "pair_index": pair_index,
          "left_index": left_index,
          "right_index": right_index,
          "left_basis": list(left_basis),
          "right_basis": list(right_basis),
          "status": status,
          "relaxation_status": relaxation,
          "seconds": time.monotonic() - pair_started,
          "coefficients": list(coefficients),
          "max_abs_coefficient": max(map(abs, coefficients), default=None),
          "verified": bool(coefficients),
        }
        stream.write(json.dumps(record) + "\n")
        stream.flush()
        if processed <= 3 or processed % 10 == 0:
          print(json.dumps({"processed": processed, **counts}), flush=True)
      if args.max_sat is not None and counts["sat"] >= args.max_sat:
        break
      if args.max_processed is not None and processed >= args.max_processed:
        break

  summary = {
    "modulus": args.modulus,
    "target": args.target,
    "left_width": args.left_width,
    "right_width": args.right_width,
    "left_family": args.left_family,
    "right_family": args.right_family,
    "left_bases_json": (
      None if args.left_bases_json is None else str(args.left_bases_json)
    ),
    "right_bases_json": (
      None if args.right_bases_json is None else str(args.right_bases_json)
    ),
    "spread_duplicates": args.spread_duplicates,
    "left_basis_count": len(left_bases),
    "right_basis_count": len(right_bases),
    "pair_count": pair_count,
    "shards": args.shards,
    "shard_index": args.shard_index,
    "processed": processed,
    "counts": counts,
    "elapsed_seconds": time.monotonic() - started,
  }
  summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
