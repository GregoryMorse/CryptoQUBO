#!/usr/bin/env python3
"""Exact sharded census of every canonical p=23 width-5 radix pair.

The universe contains 269,412 pairs after exact coordinate permutation,
paired unit scaling, and whole-side-swap quotienting.  Each fixed pair is
tested by the continuous relaxation and, when necessary, the bounded integer
max-|Q|<=2 model.  A SAT record is accepted only after exhaustive truth-table
verification.  Timeout remains unknown.  No auxiliaries are present.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.generate_qubo_mod_maxq2_cache import unit_residues
from scripts.rank_maxq2_zero_sum_radices import (
  canonical_pair,
  enumerate_radix_classes,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)
from scripts.scan_p23_maxq2_quotient import pair_identity


MODULUS = 23
WIDTH = 5
EXPECTED_PAIR_COUNT = 269_412
EXACT_STATUSES = frozenset(("relaxation_unsat", "bounded_unsat", "sat"))


def full_pairs() -> list[tuple[str, tuple[int, ...], tuple[int, ...]]]:
  classes = enumerate_radix_classes(MODULUS, WIDTH)
  if len(classes) != 156:
    raise RuntimeError(f"expected 156 radix classes, found {len(classes)}")
  pairs = {}
  for left_index, left in enumerate(classes):
    for right_class in classes[left_index:]:
      for phase in unit_residues(MODULUS):
        right = tuple(sorted(
          phase * int(weight) % MODULUS for weight in right_class
        ))
        canonical = canonical_pair(tuple(left), right, MODULUS)
        identity = pair_identity(*canonical)
        pairs[identity] = canonical
  if len(pairs) != EXPECTED_PAIR_COUNT:
    raise RuntimeError(
      f"expected {EXPECTED_PAIR_COUNT} canonical pairs, found {len(pairs)}"
    )
  return [
    (identity, *pairs[identity]) for identity in sorted(pairs)
  ]


def bits_features() -> tuple[np.ndarray, np.ndarray]:
  words = np.arange(1 << (2 * WIDTH), dtype=np.uint64)
  shifts = np.arange(2 * WIDTH, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def read_records(path: Path) -> dict[str, dict]:
  result = {}
  if not path.exists():
    return result
  with path.open(encoding="utf-8") as handle:
    for line in handle:
      try:
        row = json.loads(line)
      except json.JSONDecodeError:
        continue
      if "identity" in row:
        result[row["identity"]] = row
  return result


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def shared_pairs(path: Path, shard_index: int) -> list[
    tuple[str, tuple[int, ...], tuple[int, ...]]
]:
  """Build the full quotient once; all other shards wait for atomic publish."""
  if shard_index == 0 and not path.exists():
    rows = full_pairs()
    atomic_json(path, {
      "format": "cryptoqubo.p23-maxq2-full-pairs.v1",
      "pair_count": len(rows),
      "pairs": [[identity, list(left), list(right)]
                for identity, left, right in rows],
    })
  deadline = time.monotonic() + 900.0
  while not path.exists():
    if time.monotonic() >= deadline:
      raise TimeoutError(f"shared pair manifest was not published: {path}")
    time.sleep(0.25)
  payload = json.loads(path.read_text(encoding="utf-8"))
  rows = [
    (str(identity), tuple(map(int, left)), tuple(map(int, right)))
    for identity, left, right in payload["pairs"]
  ]
  if len(rows) != EXPECTED_PAIR_COUNT:
    raise RuntimeError("shared pair manifest has the wrong cardinality")
  return rows


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--shard-count", type=int, default=1)
  parser.add_argument("--shard-index", type=int, default=0)
  parser.add_argument("--wall-time", type=float, default=14400.0)
  parser.add_argument("--relaxation-timeout", type=float, default=0.5)
  parser.add_argument("--integer-timeout", type=float, default=3.0)
  parser.add_argument("--rounding-timeout", type=float, default=0.25)
  parser.add_argument("--rounding-trials", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--stop-file", type=Path, required=True)
  parser.add_argument("--shared-pair-manifest", type=Path)
  parser.add_argument("--manifest-only", action="store_true")
  args = parser.parse_args()
  if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
    parser.error("invalid shard count/index")

  universe = (
    shared_pairs(args.shared_pair_manifest, args.shard_index)
    if args.shared_pair_manifest else full_pairs()
  )
  candidates = [
    row for global_index, row in enumerate(universe)
    if global_index % args.shard_count == args.shard_index
  ]
  args.output_dir.mkdir(parents=True, exist_ok=True)
  manifest = {
    "format": "cryptoqubo.p23-maxq2-full-quotient-shard.v1",
    "scope": "complete canonical width-5 pair quotient",
    "full_pair_count": len(universe),
    "shard_count": args.shard_count,
    "shard_index": args.shard_index,
    "shard_pair_count": len(candidates),
  }
  atomic_json(args.output_dir / "manifest.json", manifest)
  if args.manifest_only:
    print(json.dumps(manifest, indent=2))
    return

  checkpoint = args.output_dir / "census.jsonl"
  existing = read_records(checkpoint)
  bits, features = bits_features()

  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)
  env.start()
  started = time.monotonic()
  processed = 0
  try:
    with checkpoint.open("a", encoding="utf-8") as handle:
      for order_index, (identity, left, right) in enumerate(candidates):
        if args.stop_file.exists():
          break
        previous = existing.get(identity)
        if previous and previous.get("status") in EXACT_STATUSES:
          continue
        if time.monotonic() - started >= args.wall_time:
          break
        valid_rows, groups = relation_rows(
          MODULUS, left, right, "product", 1, bits,
        )
        status, coefficients, rounds, seconds = solve_pair(
          env, features, valid_rows, groups,
          coefficient_bound=2,
          relaxation_timeout=args.relaxation_timeout,
          integer_timeout=args.integer_timeout,
          rounding_trials=args.rounding_trials,
          rounding_timeout=args.rounding_timeout,
          separation_batch=0,
          seed=args.seed + args.shard_index * 1_000_003 + order_index,
          complement_invariant_energy=False,
        )
        verified = False
        if status == "sat":
          verified = bool(coefficients) and verify(
            features, valid_rows, groups, list(map(int, coefficients)),
          )
          if not verified:
            raise RuntimeError("SAT certificate failed exhaustive verification")
        record = {
          "identity": identity,
          "global_scope": EXPECTED_PAIR_COUNT,
          "shard_index": args.shard_index,
          "left_basis": list(left),
          "right_basis": list(right),
          "total_variables": 10,
          "auxiliary_variables": 0,
          "coefficient_bound": 2,
          "status": status,
          "verified": verified,
          "coefficients": list(map(int, coefficients)) if coefficients else None,
          "rounds": int(rounds),
          "seconds": float(seconds),
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        existing[identity] = record
        processed += 1
        if status == "sat":
          atomic_json(args.stop_file, record)
          break
  finally:
    env.dispose()

  counts = Counter(row.get("status") for row in existing.values())
  summary = {
    **manifest,
    "checkpoint_records": len(existing),
    "session_processed": processed,
    "status_counts": dict(sorted(counts.items())),
    "elapsed_seconds": time.monotonic() - started,
    "stopped_on_verified_sat": args.stop_file.exists(),
    "complete": all(
      existing.get(identity, {}).get("status") in EXACT_STATUSES
      for identity, _left, _right in candidates
    ),
  }
  atomic_json(args.output_dir / "summary.json", summary)
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
