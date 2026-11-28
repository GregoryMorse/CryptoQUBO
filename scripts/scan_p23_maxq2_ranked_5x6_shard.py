#!/usr/bin/env python3
"""Sharded exact search of structurally ranked p=23 5x6 radix pairs."""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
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
  basis_similarity,
  enumerate_radix_classes,
  verified_training_pairs,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)


MODULUS = 23
EXACT_STATUSES = frozenset(("relaxation_unsat", "bounded_unsat", "sat"))


def canonical_asymmetric_pair(left, right):
  """Quotient paired unit scaling while retaining 5-bit-left orientation."""
  return min(
    (
      tuple(sorted(unit * int(weight) % MODULUS for weight in left)),
      tuple(sorted(pow(unit, -1, MODULUS) * int(weight) % MODULUS
                   for weight in right)),
    )
    for unit in unit_residues(MODULUS)
  )


def pair_identity(left, right):
  payload = json.dumps((left, right), separators=(",", ":"))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:24]


def build_ranked_pairs(beam5: int, beam6: int):
  training, rejected = verified_training_pairs()
  if rejected:
    raise RuntimeError(f"training certificate verification failed: {rejected}")
  templates = sorted({
    (int(pair["modulus"]), tuple(pair[side]))
    for pair in training for side in ("left_basis", "right_basis")
  })
  def light_rank(width: int):
    # The generic ranker also builds a 6! permutation-canonical exact-relation
    # signature for every basis.  That field is not part of its ordering and
    # is prohibitively memory-heavy across 6,478 width-six classes.
    rows = []
    for basis in enumerate_radix_classes(MODULUS, width):
      similarities = [
        basis_similarity(basis, MODULUS, template, template_modulus)
        for template_modulus, template in templates
      ]
      rows.append({
        "basis": basis,
        "score": max(similarities, default=0.0),
        "mean_top3_score": (
          sum(sorted(similarities, reverse=True)[:3])
          / min(3, len(similarities)) if similarities else 0.0
        ),
      })
    return sorted(
      rows,
      key=lambda row: (-row["score"], -row["mean_top3_score"], row["basis"]),
    )

  rank5 = light_rank(5)
  rank6 = light_rank(6)
  selected5 = rank5[:min(beam5, len(rank5))]
  selected6 = rank6[:min(beam6, len(rank6))]
  pairs = {}
  for rank_left, left_row in enumerate(selected5):
    left = tuple(left_row["basis"])
    for rank_right, right_row in enumerate(selected6):
      right_class = tuple(right_row["basis"])
      for phase in unit_residues(MODULUS):
        right = tuple(sorted(phase * weight % MODULUS
                             for weight in right_class))
        canonical = canonical_asymmetric_pair(left, right)
        identity = pair_identity(*canonical)
        priority = (
          rank_left + rank_right,
          max(rank_left, rank_right),
          rank_left,
          rank_right,
          phase,
          canonical,
        )
        previous = pairs.get(identity)
        if previous is None or priority < previous[0]:
          pairs[identity] = (priority, canonical)
  ordered = sorted(
    ((identity, *value[1], value[0][:5]) for identity, value in pairs.items()),
    key=lambda row: (row[3], row[0]),
  )
  return ordered, len(rank5), len(rank6)


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def shared_pairs(path: Path, shard_index: int, beam5: int, beam6: int):
  if shard_index == 0 and not path.exists():
    rows, class5_count, class6_count = build_ranked_pairs(beam5, beam6)
    atomic_json(path, {
      "format": "cryptoqubo.p23-maxq2-ranked-5x6-pairs.v1",
      "beam5": beam5,
      "beam6": beam6,
      "class5_count": class5_count,
      "class6_count": class6_count,
      "pair_count": len(rows),
      "pairs": [[identity, list(left), list(right), list(priority)]
                for identity, left, right, priority in rows],
    })
  deadline = time.monotonic() + 1800
  while not path.exists():
    if time.monotonic() >= deadline:
      raise TimeoutError("ranked shared manifest was not published")
    time.sleep(0.25)
  payload = json.loads(path.read_text(encoding="utf-8"))
  if payload["beam5"] != beam5 or payload["beam6"] != beam6:
    raise RuntimeError("ranked manifest beam mismatch")
  return [
    (identity, tuple(left), tuple(right), tuple(priority))
    for identity, left, right, priority in payload["pairs"]
  ], payload


def read_records(path: Path):
  result = {}
  if not path.exists():
    return result
  for line in path.read_text(encoding="utf-8").splitlines():
    try:
      row = json.loads(line)
    except json.JSONDecodeError:
      continue
    result[row["identity"]] = row
  return result


def bits_features():
  words = np.arange(1 << 11, dtype=np.uint64)
  shifts = np.arange(11, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--beam5", type=int, default=64)
  parser.add_argument("--beam6", type=int, default=256)
  parser.add_argument("--shard-count", type=int, default=44)
  parser.add_argument("--shard-index", type=int, required=True)
  parser.add_argument("--wall-time", type=float, default=14400)
  parser.add_argument("--relaxation-timeout", type=float, default=1)
  parser.add_argument("--integer-timeout", type=float, default=10)
  parser.add_argument("--rounding-timeout", type=float, default=0.5)
  parser.add_argument("--rounding-trials", type=int, default=8)
  parser.add_argument("--seed", type=int, default=20260812)
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--stop-file", type=Path, required=True)
  parser.add_argument("--shared-pair-manifest", type=Path, required=True)
  args = parser.parse_args()

  universe, shared = shared_pairs(
    args.shared_pair_manifest, args.shard_index, args.beam5, args.beam6,
  )
  candidates = [row for index, row in enumerate(universe)
                if index % args.shard_count == args.shard_index]
  args.output_dir.mkdir(parents=True, exist_ok=True)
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
      for order_index, (identity, left, right, priority) in enumerate(candidates):
        if args.stop_file.exists() or time.monotonic() - started >= args.wall_time:
          break
        if existing.get(identity, {}).get("status") in EXACT_STATUSES:
          continue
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
          "left_basis": list(left), "right_basis": list(right),
          "priority": list(priority),
          "total_variables": 11, "auxiliary_variables": 0,
          "coefficient_bound": 2, "status": status,
          "coefficients": list(map(int, coefficients)) if coefficients else None,
          "verified": verified, "rounds": int(rounds),
          "seconds": float(seconds), "shard_index": args.shard_index,
        }
        handle.write(json.dumps(record, separators=(",", ":")) + "\n")
        handle.flush()
        existing[identity] = record
        processed += 1
        if verified:
          atomic_json(args.stop_file, record)
          break
  finally:
    env.dispose()

  summary = {
    "format": "cryptoqubo.p23-maxq2-ranked-5x6-shard.v1",
    "beam5": args.beam5, "beam6": args.beam6,
    "ranked_pair_count": shared["pair_count"],
    "shard_index": args.shard_index, "shard_count": args.shard_count,
    "shard_pair_count": len(candidates),
    "checkpoint_records": len(existing), "session_processed": processed,
    "status_counts": dict(Counter(row["status"] for row in existing.values())),
    "elapsed_seconds": time.monotonic() - started,
    "stopped_on_verified_sat": args.stop_file.exists(),
  }
  atomic_json(args.output_dir / "summary.json", summary)
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
