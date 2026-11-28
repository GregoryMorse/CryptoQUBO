#!/usr/bin/env python3
"""Checkpointed exact max-|Q|<=2 census of the p=23 G2 shortlist.

The scanned shortlist is the 11,616 relative-phase pairs induced by the
top-32 G2-ranked width-five, unit-covering radix classes.  The full 156-class
quotient is substantially larger and is counted independently in the output;
this program never describes the shortlist denominator as the full universe.
Coordinate
permutations, paired unit scaling ``(L,R)->(tL,t^-1 R)``, and whole-side swap
are quotiented exactly.  G2 scores and the interleaved strata affect search
order only; they never prune candidates or certify feasibility.

Each fixed radix pair is tested first by the continuous relaxation and then,
when necessary, by the bounded integer model from
``scan_modular_basis_pair_catalog``.  SAT certificates are exhaustively
verified on all 2^10 Boolean words.  Timeouts are archived as unknown.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
import time
from typing import Iterable, Mapping, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.rank_maxq2_zero_sum_radices import (
  candidate_pair_rows,
  canonical_pair,
  enumerate_radix_classes,
  rank_bases,
  verified_training_pairs,
)
from scripts.scan_modular_basis_pair_catalog import (
  qubo_features,
  relation_rows,
  solve_pair,
  verify,
)


MODULUS = 23
WIDTH = 5
BEAM_WIDTH = 32
EXPECTED_SHORTLIST_PAIR_COUNT = 11_616
EXPECTED_FULL_PAIR_COUNT = 269_412
DEFAULT_OUTPUT_DIR = (
  ROOT / "research_results" / "maxq2_tournament" / "p23_quotient_census"
)
DEFAULT_SEED_RESULTS = (
  ROOT / "research_results" / "maxq2_tournament" / "group_rank_lane"
  / "solve_results.jsonl"
)
DECIDED_STATUSES = frozenset(("relaxation_unsat", "bounded_unsat", "sat"))


def pair_identity(left: Sequence[int], right: Sequence[int]) -> str:
  """Stable identity after the exact product-symmetry quotient."""
  canonical = canonical_pair(tuple(left), tuple(right), MODULUS)
  payload = json.dumps(canonical, separators=(",", ":"))
  return hashlib.sha256(payload.encode("ascii")).hexdigest()[:24]


def exact_pair_count(
    classes: Sequence[Sequence[int]], modulus: int = MODULUS,
) -> int:
  """Count the full relative-phase quotient by explicit canonicalization."""
  # Import locally to keep the exact symmetry action in a single source.
  from scripts.generate_qubo_mod_maxq2_cache import unit_residues
  pairs = set()
  for first_index, left in enumerate(classes):
    for right_class in classes[first_index:]:
      for phase in unit_residues(modulus):
        right = tuple(sorted(phase * int(weight) % modulus for weight in right_class))
        pairs.add(canonical_pair(tuple(left), right, modulus))
  return len(pairs)


def build_candidate_rows() -> list[dict]:
  """Reproduce the complete G2 top-32 relative-phase quotient."""
  training, rejected = verified_training_pairs()
  if rejected:
    raise RuntimeError(f"training certificate verification failed: {rejected}")
  templates = sorted({
    (int(pair["modulus"]), tuple(pair[side]))
    for pair in training
    for side in ("left_basis", "right_basis")
  })
  classes = enumerate_radix_classes(MODULUS, WIDTH)
  if len(classes) != 156:
    raise RuntimeError(f"expected 156 p=23 radix classes, found {len(classes)}")
  ranking = rank_bases(classes, MODULUS, templates)
  rows = candidate_pair_rows(ranking, MODULUS, training, BEAM_WIDTH)
  result = []
  seen = set()
  for rank, row in enumerate(rows, 1):
    left, right = canonical_pair(
      tuple(row["left_basis"]), tuple(row["right_basis"]), MODULUS
    )
    identity = pair_identity(left, right)
    if identity in seen:
      raise RuntimeError(f"duplicate canonical candidate {left}, {right}")
    seen.add(identity)
    result.append({
      "identity": identity,
      "g2_rank": rank,
      "left_basis": left,
      "right_basis": right,
      "g2_score": float(row["score"]),
      "individual_score": float(row["individual_score"]),
      "fiber_profile": tuple(map(int, row["fiber_profile"])),
      "nuisance": tuple(map(int, row["nuisance"])),
    })
  if len(result) != EXPECTED_SHORTLIST_PAIR_COUNT:
    raise RuntimeError(
      f"expected {EXPECTED_SHORTLIST_PAIR_COUNT} shortlist pairs, found {len(result)}"
    )
  return result


def interleaved_order(
    rows: Sequence[Mapping], strata: int = 12, priority_slots: int = 3,
) -> list[dict]:
  """Favor G2 rank while reserving one slot per cycle for distant strata.

  With the defaults, three of every four selections take the best unvisited
  global G2 rank.  The fourth rotates through score-rank strata 2..12.  This
  supplies broad training data early without weakening exact coverage.
  """
  if strata < 2:
    raise ValueError("strata must be at least two")
  if priority_slots < 1:
    raise ValueError("priority_slots must be positive")
  ranked = [dict(row) for row in sorted(rows, key=lambda row: row["g2_rank"])]
  buckets: list[list[dict]] = [[] for _ in range(strata)]
  for position, row in enumerate(ranked):
    bucket = min(strata - 1, position * strata // len(ranked))
    row["score_stratum"] = bucket
    buckets[bucket].append(row)
  bucket_positions = [0] * strata
  global_position = 0
  diversity_stratum = 1
  emitted: set[str] = set()
  ordered: list[dict] = []

  def take_global() -> dict | None:
    nonlocal global_position
    while global_position < len(ranked):
      candidate = ranked[global_position]
      global_position += 1
      if candidate["identity"] not in emitted:
        return candidate
    return None

  def take_diverse() -> dict | None:
    nonlocal diversity_stratum
    for _ in range(strata - 1):
      bucket_index = diversity_stratum
      diversity_stratum = 1 + diversity_stratum % (strata - 1)
      bucket = buckets[bucket_index]
      while bucket_positions[bucket_index] < len(bucket):
        candidate = bucket[bucket_positions[bucket_index]]
        bucket_positions[bucket_index] += 1
        if candidate["identity"] not in emitted:
          return candidate
    return None

  cycle = priority_slots + 1
  while len(ordered) < len(ranked):
    candidate = (
      take_diverse() if len(ordered) % cycle == priority_slots else take_global()
    )
    if candidate is None:
      candidate = take_global()
    if candidate is None:
      # Global cursor can be exhausted after diversity jumped ahead.  Drain
      # every bucket deterministically.
      for bucket_index, bucket in enumerate(buckets):
        while bucket_positions[bucket_index] < len(bucket):
          item = bucket[bucket_positions[bucket_index]]
          bucket_positions[bucket_index] += 1
          if item["identity"] not in emitted:
            candidate = item
            break
        if candidate is not None:
          break
    if candidate is None:
      raise RuntimeError("interleaving lost candidates")
    candidate = dict(candidate)
    candidate["order_index"] = len(ordered)
    emitted.add(candidate["identity"])
    ordered.append(candidate)
  return ordered


def json_ready(value):
  if isinstance(value, dict):
    return {str(key): json_ready(item) for key, item in value.items()}
  if isinstance(value, (tuple, list)):
    return [json_ready(item) for item in value]
  if isinstance(value, np.generic):
    return value.item()
  return value


def atomic_json(path: Path, payload) -> None:
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(json_ready(payload), indent=2) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def read_jsonl(path: Path) -> list[dict]:
  if not path.exists():
    return []
  records = []
  lines = path.read_text(encoding="utf-8").splitlines()
  for line_number, line in enumerate(lines, 1):
    if not line.strip():
      continue
    try:
      records.append(json.loads(line))
    except json.JSONDecodeError:
      # A killed process can leave only the final append incomplete.
      if line_number != len(lines):
        raise
  return records


def checkpoint_index(records: Iterable[Mapping]) -> dict[str, dict]:
  result = {}
  for record in records:
    identity = record.get("identity")
    if not identity and "left_basis" in record and "right_basis" in record:
      identity = pair_identity(record["left_basis"], record["right_basis"])
    if not identity:
      continue
    if identity in result and result[identity].get("status") != record.get("status"):
      old_status = result[identity].get("status")
      new_status = record.get("status")
      # A later exact retry may resolve an earlier unknown.  Two contradictory
      # exact decisions remain a hard error.
      if old_status in DECIDED_STATUSES and new_status in DECIDED_STATUSES:
        raise RuntimeError(f"conflicting exact checkpoint results for {identity}")
    result[identity] = dict(record)
  return result


def seed_records(path: Path, candidates: Mapping[str, Mapping]) -> list[dict]:
  result = []
  for source in read_jsonl(path):
    identity = pair_identity(source["left_basis"], source["right_basis"])
    if identity not in candidates:
      continue
    status = source.get("status", "unknown")
    if status == "sat" and not source.get("verified"):
      continue
    row = dict(candidates[identity])
    row.update({
      "status": status,
      "coefficients": source.get("coefficients"),
      "verified": bool(source.get("verified", False)),
      "rounds": int(source.get("rounds", 0)),
      "seconds": float(source.get("seconds", 0.0)),
      "source": str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path),
      "seeded": True,
    })
    result.append(row)
  return result


def summary_payload(
    records: Sequence[Mapping], shortlist_total: int, session_seconds: float,
    session_processed: int,
    full_total: int = EXPECTED_FULL_PAIR_COUNT,
) -> dict:
  unique = checkpoint_index(records)
  counts = Counter(record.get("status", "unknown") for record in unique.values())
  decided = sum(counts[status] for status in DECIDED_STATUSES)
  processed = len(unique)
  solve_seconds = sum(float(record.get("seconds", 0.0)) for record in unique.values())
  if session_seconds > 0 and session_processed > 0:
    rate = session_processed / session_seconds
    rate_source = "current-session-wall-clock"
  elif solve_seconds > 0 and processed > 0:
    rate = processed / solve_seconds
    rate_source = "aggregate-recorded-solver-seconds"
  else:
    rate = 0.0
    rate_source = "unavailable"
  shortlist_remaining = shortlist_total - processed
  shortlist_extrapolated = shortlist_remaining / rate if rate > 0 else None
  full_extrapolated = (full_total - processed) / rate if rate > 0 else None
  return {
    "format": "cryptoqubo.p23-maxq2-quotient-census.v1",
    "modulus": MODULUS,
    "target": 1,
    "widths": [WIDTH, WIDTH],
    "auxiliary_variables": 0,
    "coefficient_bound": 2,
    "full_156_class_quotient_pairs": full_total,
    "g2_top32_shortlist_pairs": shortlist_total,
    "processed_unique": processed,
    "shortlist_coverage_fraction": processed / shortlist_total,
    "full_quotient_coverage_fraction": processed / full_total,
    "status_counts": dict(sorted(counts.items())),
    "exact_decisions": decided,
    "exact_decision_fraction_of_processed": decided / processed if processed else 0.0,
    "unknown": processed - decided,
    "verified_sat": sum(
      record.get("status") == "sat" and record.get("verified", False)
      for record in unique.values()
    ),
    "recorded_solver_seconds": solve_seconds,
    "session": {
      "elapsed_seconds": session_seconds,
      "processed": session_processed,
      "throughput_pairs_per_second": rate,
      "throughput_source": rate_source,
    },
    "extrapolated_shortlist_remaining_seconds_at_session_rate": shortlist_extrapolated,
    "extrapolated_full_quotient_remaining_seconds_at_session_rate": full_extrapolated,
    "timeouts_are_unknown": True,
    "ordering": (
      "three best-unvisited G2 ranks, then one round-robin sample from "
      "score-rank strata 2..12"
    ),
    "sound_quotient": [
      "coordinate permutations within each side",
      "paired unit scaling (L,R)->(tL,t^-1R)",
      "whole-side swap",
    ],
    "warning": "G2 scores and strata order candidates only; they do not prune.",
  }


def retry_resolution_payload(records: Sequence[Mapping]) -> dict:
  """Report unknown-to-exact transitions without rewriting history."""
  latest = {}
  resolutions = []
  for record in records:
    identity = record.get("identity")
    if not identity:
      continue
    previous = latest.get(identity)
    if (
        previous is not None
        and previous.get("status") not in DECIDED_STATUSES
        and record.get("status") in DECIDED_STATUSES
    ):
      resolutions.append({
        "identity": identity,
        "prior_status": previous.get("status"),
        "resolved_status": record.get("status"),
        "g2_rank": record.get("g2_rank"),
        "order_index": record.get("order_index"),
        "left_basis": record.get("left_basis"),
        "right_basis": record.get("right_basis"),
        "retry_seconds": record.get("seconds"),
        "verified": bool(record.get("verified", False)),
      })
    latest[identity] = record
  return {
    "format": "cryptoqubo.p23-maxq2-quotient-unknown-retries.v1",
    "resolution_count": len(resolutions),
    "resolutions": resolutions,
    "note": "Earlier unknown records remain in census.jsonl; latest exact retry wins.",
  }


def make_bits_features() -> tuple[np.ndarray, np.ndarray]:
  variable_count = 2 * WIDTH
  words = np.arange(1 << variable_count, dtype=np.uint64)
  shifts = np.arange(variable_count, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  return bits, qubo_features(bits)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
  parser.add_argument("--wall-time", type=float, default=1200.0)
  parser.add_argument("--max-pairs", type=int, default=0)
  parser.add_argument("--relaxation-timeout", type=float, default=0.5)
  parser.add_argument("--integer-timeout", type=float, default=3.0)
  parser.add_argument("--rounding-timeout", type=float, default=0.25)
  parser.add_argument("--rounding-trials", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260810)
  parser.add_argument("--seed-results", type=Path, default=DEFAULT_SEED_RESULTS)
  parser.add_argument("--no-seed-results", action="store_true")
  parser.add_argument(
    "--retry-unknown", action="store_true",
    help="retry checkpoint records whose status is not an exact decision",
  )
  parser.add_argument("--manifest-only", action="store_true")
  parser.add_argument("--summary-only", action="store_true")
  args = parser.parse_args()
  if args.wall_time < 0 or args.max_pairs < 0:
    parser.error("wall time and max pairs must be nonnegative")

  args.output_dir.mkdir(parents=True, exist_ok=True)
  checkpoint_path = args.output_dir / "census.jsonl"
  if args.summary_only:
    records = read_jsonl(checkpoint_path)
    summary = summary_payload(
      records, EXPECTED_SHORTLIST_PAIR_COUNT, 0.0, 0,
      EXPECTED_FULL_PAIR_COUNT,
    )
    atomic_json(args.output_dir / "summary.json", summary)
    atomic_json(
      args.output_dir / "unknown_retries.json",
      retry_resolution_payload(records),
    )
    print(json.dumps(summary, indent=2))
    return

  candidates = interleaved_order(build_candidate_rows())
  full_classes = enumerate_radix_classes(MODULUS, WIDTH)
  full_pair_count = exact_pair_count(full_classes)
  if full_pair_count != EXPECTED_FULL_PAIR_COUNT:
    raise RuntimeError(
      f"full quotient count drifted: expected {EXPECTED_FULL_PAIR_COUNT}, "
      f"found {full_pair_count}"
    )
  by_identity = {row["identity"]: row for row in candidates}
  atomic_json(args.output_dir / "candidate_manifest.json", {
    "format": "cryptoqubo.p23-maxq2-quotient-manifest.v1",
    "scope": "G2 top-32 shortlist, not the full 156-class quotient",
    "full_radix_classes": len(full_classes),
    "full_quotient_pair_count": full_pair_count,
    "shortlist_radix_classes": BEAM_WIDTH,
    "shortlist_pair_count": len(candidates),
    "candidates": candidates,
  })
  if args.manifest_only:
    print(json.dumps({
      "full_quotient_pair_count": full_pair_count,
      "shortlist_pair_count": len(candidates),
    }, indent=2))
    return

  existing_records = read_jsonl(checkpoint_path)
  existing = checkpoint_index(existing_records)
  if not existing and not args.no_seed_results and args.seed_results.exists():
    seeded = seed_records(args.seed_results, by_identity)
    with checkpoint_path.open("a", encoding="utf-8") as handle:
      for record in sorted(seeded, key=lambda item: item["order_index"]):
        handle.write(json.dumps(json_ready(record), separators=(",", ":")) + "\n")
        handle.flush()
    existing_records.extend(seeded)
    existing = checkpoint_index(existing_records)

  bits, features = make_bits_features()
  import gurobipy as gp
  env = gp.Env(empty=True)
  env.setParam("OutputFlag", 0)
  env.setParam("Threads", 1)  # Per-pair models are deliberately memory-light.
  env.start()
  session_started = time.monotonic()
  session_processed = 0
  found_sat = False
  try:
    with checkpoint_path.open("a", encoding="utf-8") as handle:
      for row in candidates:
        if row["identity"] in existing:
          if existing[row["identity"]].get("status") == "sat":
            found_sat = True
            break
          if (
              not args.retry_unknown
              or existing[row["identity"]].get("status") in DECIDED_STATUSES
          ):
            continue
        elapsed = time.monotonic() - session_started
        if args.wall_time and elapsed >= args.wall_time:
          break
        if args.max_pairs and session_processed >= args.max_pairs:
          break
        remaining = args.wall_time - elapsed if args.wall_time else None
        relaxation_timeout = args.relaxation_timeout
        integer_timeout = args.integer_timeout
        if remaining is not None:
          relaxation_timeout = min(relaxation_timeout, max(0.01, remaining))
          integer_timeout = min(integer_timeout, max(0.0, remaining - relaxation_timeout))
        left = tuple(row["left_basis"])
        right = tuple(row["right_basis"])
        valid_rows, groups = relation_rows(
          MODULUS, left, right, "product", 1, bits
        )
        status, coefficients, rounds, seconds = solve_pair(
          env, features, valid_rows, groups,
          coefficient_bound=2,
          relaxation_timeout=relaxation_timeout,
          integer_timeout=integer_timeout,
          rounding_trials=args.rounding_trials,
          rounding_timeout=min(args.rounding_timeout, relaxation_timeout),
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
          "source": "local-census",
          "seeded": False,
        }
        handle.write(json.dumps(json_ready(record), separators=(",", ":")) + "\n")
        handle.flush()
        existing_records.append(record)
        existing[row["identity"]] = record
        session_processed += 1
        if status == "sat":
          found_sat = True
          break
  finally:
    env.dispose()

  session_seconds = time.monotonic() - session_started
  summary = summary_payload(
    existing_records, len(candidates), session_seconds, session_processed,
    full_pair_count,
  )
  summary["stopped_on_verified_sat"] = found_sat
  atomic_json(args.output_dir / "summary.json", summary)
  atomic_json(
    args.output_dir / "unknown_retries.json",
    retry_resolution_payload(existing_records),
  )
  print(json.dumps(summary, indent=2))


if __name__ == "__main__":
  main()
