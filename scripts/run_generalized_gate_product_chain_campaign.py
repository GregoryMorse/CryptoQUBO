#!/usr/bin/env python3
"""Parallel exact generalized-gate chain decisions for fixed products."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.scan_modular_square_bases import ranked_bases


def product_domain_score(
  modulus: int,
  target: int,
  left_counts: tuple[int, ...],
  right_counts: tuple[int, ...],
) -> tuple[int, int, int]:
  domains = tuple(
    left_counts[left] * right_counts[right]
    for left in range(modulus)
    for right in range(modulus)
    if left * right % modulus == target
  )
  return min(domains), sum(domains), -max(domains)


def canonical_product_pair(
  modulus: int,
  left_basis: tuple[int, ...],
  right_basis: tuple[int, ...],
) -> tuple[tuple[int, ...], tuple[int, ...]]:
  return min(
    (
      tuple(sorted(unit * weight % modulus for weight in left_basis)),
      tuple(sorted(
        pow(unit, -1, modulus) * weight % modulus
        for weight in right_basis
      )),
    )
    for unit in range(1, modulus)
    if math.gcd(unit, modulus) == 1
  )


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-width", type=int, required=True)
  parser.add_argument("--right-width", type=int, required=True)
  parser.add_argument("--auxiliary-budget", type=int, required=True)
  parser.add_argument("--domain-auxiliaries", type=int, default=0)
  parser.add_argument("--max-gates", type=int)
  parser.add_argument("--rank-limit", type=int, default=16)
  parser.add_argument("--enumeration-limit", type=int, default=1_000)
  parser.add_argument("--max-pairs", type=int, default=64)
  parser.add_argument("--workers", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()

  target = args.target % args.modulus
  cover = set(range(args.modulus))
  left, left_count, left_truncated = ranked_bases(
    args.modulus,
    args.left_width,
    cover,
    args.rank_limit,
    args.enumeration_limit or None,
    preferred_total=args.modulus - 1,
  )
  right, right_count, right_truncated = ranked_bases(
    args.modulus,
    args.right_width,
    cover,
    args.rank_limit,
    args.enumeration_limit or None,
    preferred_total=args.modulus - 1,
  )
  unique = {}
  for (_left_score, left_basis, left_counts), (
    _right_score, right_basis, right_counts
  ) in itertools.product(left, right):
    canonical = canonical_product_pair(
      args.modulus, left_basis, right_basis
    )
    candidate = (
      product_domain_score(
        args.modulus, target, left_counts, right_counts
      ),
      left_basis,
      right_basis,
    )
    if canonical not in unique or candidate > unique[canonical]:
      unique[canonical] = candidate
  pairs = sorted(unique.values(), reverse=True)[:args.max_pairs]
  maximum_gates = args.max_gates or (
    args.right_width + args.auxiliary_budget
  )
  directory = (
    args.output_directory if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  directory.mkdir(parents=True, exist_ok=True)
  campaign = {
    "format": "cryptoqubo.generalized-gate-product-chain-campaign",
    "modulus": args.modulus,
    "target": target,
    "left_width": args.left_width,
    "right_width": args.right_width,
    "circuit_auxiliary_budget": args.auxiliary_budget,
    "domain_auxiliaries": args.domain_auxiliaries,
    "maximum_total_variables": (
      args.left_width + args.right_width + args.auxiliary_budget
      + args.domain_auxiliaries
    ),
    "max_gates": maximum_gates,
    "left_bases_enumerated": left_count,
    "left_enumeration_truncated": left_truncated,
    "right_bases_enumerated": right_count,
    "right_enumeration_truncated": right_truncated,
    "ranked_pairs": len(pairs),
  }
  (directory / "campaign.json").write_text(
    json.dumps(campaign, indent=2) + "\n", encoding="utf-8"
  )

  def run(job):
    number, (_score, left_basis, right_basis) = job
    output = directory / f"pair-{number:05d}.json"
    if output.exists():
      try:
        payload = json.loads(output.read_text(encoding="utf-8"))
        if payload.get("status") in {"sat", "unsat"}:
          return number, output, payload.get("status"), "existing"
      except (OSError, json.JSONDecodeError):
        pass
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_generalized_gate_radix_chain.py"),
      str(args.modulus),
      "--left-basis", ",".join(map(str, left_basis)),
      "--right-basis", ",".join(map(str, right_basis)),
      "--relation", "fixed_product",
      "--target", str(target),
      "--max-gates", str(maximum_gates),
      "--auxiliary-budget", str(args.auxiliary_budget),
      "--output", str(output),
    ]
    try:
      completed = subprocess.run(
        command,
        cwd=ROOT,
        text=True,
        capture_output=True,
        timeout=args.timeout,
      )
      detail = completed.stdout.strip() or completed.stderr.strip()
      status = "process_failure"
    except subprocess.TimeoutExpired:
      return number, output, "timeout", "process-level timeout"
    if output.exists():
      try:
        status = json.loads(
          output.read_text(encoding="utf-8")
        ).get("status", status)
      except (OSError, json.JSONDecodeError):
        pass
    return number, output, status, detail

  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, job): job for job in enumerate(pairs)
    }
    for future in as_completed(futures):
      number, output, status, detail = future.result()
      record = {
        "number": number,
        "output": output.relative_to(ROOT).as_posix(),
        "status": status,
        "detail": detail[-1000:],
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      (directory / "manifest.json").write_text(
        json.dumps({
          **campaign,
          "completed": sorted(records, key=lambda item: item["number"]),
        }, indent=2) + "\n",
        encoding="utf-8",
      )
      if status == "sat":
        for pending in futures:
          pending.cancel()
        break


if __name__ == "__main__":
  main()
