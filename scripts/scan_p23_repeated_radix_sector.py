#!/usr/bin/env python3
"""Exact max-|Q|<=2 scan of repeated-weight p=23 radix sectors.

This complements ``scan_p23_maxq2_quotient.py``.  The earlier G2 top-32
shortlist contained only one of the eight width-five radix classes having a
repeated weight.  Here the candidate universe is defined structurally:

``both``
    Both operand radices have a repeated weight.
``either``
    At least one operand radix has a repeated weight.

Coordinate permutations, paired unit scaling and whole-side swap are
quotiented exactly.  Ranking affects order only.  Each fixed pair is decided
by the existing continuous-relaxation/bounded-integer pipeline; every SAT
incumbent is exhaustively verified on all 2^10 Boolean assignments.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time
from typing import Mapping, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import unit_residues
from scripts.rank_maxq2_zero_sum_radices import (
  canonical_pair,
  enumerate_radix_classes,
  normalize_radix,
  rank_bases,
  verified_training_pairs,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)
from scripts.scan_p23_maxq2_quotient import (
  DECIDED_STATUSES,
  atomic_json,
  checkpoint_index,
  json_ready,
  pair_identity,
  read_jsonl,
)


MODULUS = 23
WIDTH = 5
DEFAULT_OUTPUT = (
  ROOT / "research_results" / "maxq2_tournament"
  / "repeated_radix_group" / "p23_repeated_sector"
)


def multiplicity_partition(basis: Sequence[int]) -> tuple[int, ...]:
  """Return the descending multiplicities of equal radix weights."""
  return tuple(sorted(Counter(map(int, basis)).values(), reverse=True))


def has_repeated_weight(basis: Sequence[int]) -> bool:
  return multiplicity_partition(basis)[0] > 1


def sector_accepts(
    left: Sequence[int], right: Sequence[int], sector: str,
) -> bool:
  repeated = (has_repeated_weight(left), has_repeated_weight(right))
  if sector == "both":
    return all(repeated)
  if sector == "either":
    return any(repeated)
  raise ValueError(f"unknown sector {sector!r}")


def ranked_classes() -> tuple[list[tuple[int, ...]], dict[tuple[int, ...], int]]:
  training, rejected = verified_training_pairs()
  if rejected:
    raise RuntimeError(f"training certificate verification failed: {rejected}")
  templates = sorted({
    (int(pair["modulus"]), tuple(pair[side]))
    for pair in training
    for side in ("left_basis", "right_basis")
  })
  classes = enumerate_radix_classes(MODULUS, WIDTH)
  ranking = rank_bases(classes, MODULUS, templates)
  rank = {tuple(row["basis"]): index for index, row in enumerate(ranking, 1)}
  return classes, rank


def build_sector_candidates(sector: str = "both") -> tuple[list[dict], dict]:
  """Build the complete symmetry quotient for a repeated-weight sector."""
  classes, class_rank = ranked_classes()
  repeated_classes = [basis for basis in classes if has_repeated_weight(basis)]
  seen: dict[tuple[tuple[int, ...], tuple[int, ...]], dict] = {}
  for first_index, first in enumerate(classes):
    for second in classes[first_index:]:
      if not sector_accepts(first, second, sector):
        continue
      for phase in unit_residues(MODULUS):
        phased = tuple(sorted(phase * weight % MODULUS for weight in second))
        left, right = canonical_pair(first, phased, MODULUS)
        key = (left, right)
        if key in seen:
          continue
        left_class = normalize_radix(left, MODULUS)
        right_class = normalize_radix(right, MODULUS)
        seen[key] = {
          "identity": pair_identity(left, right),
          "left_basis": left,
          "right_basis": right,
          "left_partition": multiplicity_partition(left),
          "right_partition": multiplicity_partition(right),
          "left_class_rank": class_rank[left_class],
          "right_class_rank": class_rank[right_class],
        }
  rows = sorted(
    seen.values(),
    key=lambda row: (
      max(row["left_class_rank"], row["right_class_rank"]),
      row["left_class_rank"] + row["right_class_rank"],
      row["left_basis"], row["right_basis"],
    ),
  )
  for index, row in enumerate(rows):
    row["order_index"] = index
  metadata = {
    "all_width5_classes": len(classes),
    "repeated_weight_classes": len(repeated_classes),
    "repeated_classes": repeated_classes,
    "sector": sector,
    "exact_quotient_pairs": len(rows),
  }
  return rows, metadata


def bits_and_features() -> tuple[np.ndarray, np.ndarray]:
  words = np.arange(1 << (2 * WIDTH), dtype=np.uint64)
  shifts = np.arange(2 * WIDTH, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def summarize(
    records: Sequence[Mapping], candidate_count: int, metadata: Mapping,
    elapsed: float, processed_now: int,
) -> dict:
  unique = checkpoint_index(records)
  counts = Counter(row.get("status", "unknown") for row in unique.values())
  decided = sum(counts[name] for name in DECIDED_STATUSES)
  return {
    "format": "cryptoqubo.p23-maxq2-repeated-radix-sector.v1",
    "modulus": MODULUS,
    "target": 1,
    "widths": [WIDTH, WIDTH],
    "auxiliary_variables": 0,
    "coefficient_bound": 2,
    **dict(metadata),
    "processed_unique": len(unique),
    "coverage_fraction": len(unique) / candidate_count if candidate_count else 1.0,
    "status_counts": dict(sorted(counts.items())),
    "exact_decisions": decided,
    "unknown": len(unique) - decided,
    "verified_sat": sum(
      row.get("status") == "sat" and row.get("verified", False)
      for row in unique.values()
    ),
    "session_seconds": elapsed,
    "session_processed": processed_now,
    "timeouts_are_unknown": True,
    "ordering_is_not_pruning": True,
    "sound_quotient": [
      "coordinate permutations within each side",
      "paired unit scaling (L,R)->(tL,t^-1R)",
      "whole-side swap",
    ],
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--sector", choices=("both", "either"), default="both")
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--max-pairs", type=int, default=0)
  parser.add_argument("--relaxation-timeout", type=float, default=0.5)
  parser.add_argument("--integer-timeout", type=float, default=3.0)
  parser.add_argument("--rounding-timeout", type=float, default=0.25)
  parser.add_argument("--rounding-trials", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260810)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--manifest-only", action="store_true")
  parser.add_argument("--retry-unknown", action="store_true")
  args = parser.parse_args()
  if args.shard_count < 1:
    parser.error("shard count must be positive")
  if not 0 <= args.shard_index < args.shard_count:
    parser.error("shard index must satisfy 0 <= index < count")

  args.output_dir.mkdir(parents=True, exist_ok=True)
  all_candidates, metadata = build_sector_candidates(args.sector)
  candidates = [
    row for row in all_candidates
    if int(row["identity"], 16) % args.shard_count == args.shard_index
  ]
  metadata = {
    **metadata,
    "full_sector_quotient_pairs": len(all_candidates),
    "shard_count": args.shard_count,
    "shard_index": args.shard_index,
    "shard_quotient_pairs": len(candidates),
  }
  manifest = {
    "format": "cryptoqubo.p23-maxq2-repeated-radix-manifest.v1",
    **metadata,
    "candidates": candidates,
  }
  atomic_json(args.output_dir / "candidate_manifest.json", manifest)
  if args.manifest_only:
    print(json.dumps({key: value for key, value in metadata.items()
                      if key != "repeated_classes"}, indent=2))
    return

  checkpoint = args.output_dir / "census.jsonl"
  records = read_jsonl(checkpoint)
  existing = checkpoint_index(records)
  bits, features = bits_and_features()

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  processed = 0
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for row in candidates:
        prior = existing.get(row["identity"])
        if prior is not None and (
            not args.retry_unknown or prior.get("status") in DECIDED_STATUSES
        ):
          continue
        elapsed = time.monotonic() - started
        if args.wall_time and elapsed >= args.wall_time:
          break
        if args.max_pairs and processed >= args.max_pairs:
          break
        left = tuple(row["left_basis"])
        right = tuple(row["right_basis"])
        valid_rows, groups = relation_rows(
          MODULUS, left, right, "product", 1, bits
        )
        status, coefficients, rounds, seconds = solve_pair(
          env, features, valid_rows, groups,
          coefficient_bound=2,
          relaxation_timeout=args.relaxation_timeout,
          integer_timeout=args.integer_timeout,
          rounding_trials=args.rounding_trials,
          rounding_timeout=args.rounding_timeout,
          separation_batch=0,
          seed=args.seed + int(row["order_index"]),
          complement_invariant_energy=False,
        )
        verified = False
        if status == "sat":
          verified = bool(coefficients) and verify(
            features, valid_rows, groups, list(map(int, coefficients))
          )
          if not verified:
            raise RuntimeError("SAT certificate failed exhaustive verification")
        record = {
          **row,
          "status": status,
          "coefficients": coefficients,
          "verified": verified,
          "rounds": int(rounds),
          "seconds": float(seconds),
        }
        handle.write(json.dumps(json_ready(record), separators=(",", ":")) + "\n")
        handle.flush()
        records.append(record)
        existing[row["identity"]] = record
        processed += 1
        if status == "sat":
          break
  finally:
    env.dispose()

  summary = summarize(
    records, len(candidates), metadata, time.monotonic() - started, processed
  )
  atomic_json(args.output_dir / "summary.json", summary)
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
