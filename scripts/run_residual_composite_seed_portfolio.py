#!/usr/bin/env python3
"""Search one synthesized companion beside a composite residual state."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import itertools
from pathlib import Path
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from scripts.synthesize_residual_cell_allsubs import (  # noqa: E402
  STRUCTURED_SIGNALS, _structured_values,
)


FULL = (1 << 64) - 1
SOLVER = ROOT / "scripts" / "synthesize_residual_cell_allsubs.py"


def _columns() -> dict[str, int]:
  columns = {name: 0 for name in STRUCTURED_SIGNALS}
  for word in range(64):
    values = _structured_values(tuple((word >> bit) & 1 for bit in range(6)))
    for name, value in values.items():
      columns[name] |= value << word
  return columns


def _candidate_codes() -> dict[int, list[str]]:
  base = _columns()
  base_codes = set(base.values()) | {0, FULL}
  candidates: dict[int, list[str]] = {}

  def add(code: int, provenance: str) -> None:
    code &= FULL
    code = min(code, code ^ FULL)  # free output negation
    if code in base_codes or (code ^ FULL) in base_codes:
      return
    candidates.setdefault(code, []).append(provenance)

  names = tuple(base)
  for left_index, left_name in enumerate(names):
    left = base[left_name]
    for right_name in names[left_index + 1:]:
      right = base[right_name]
      add(left ^ right, f"{left_name} XOR {right_name}")
      for negate_left in (0, 1):
        for negate_right in (0, 1):
          lhs = left ^ (FULL if negate_left else 0)
          rhs = right ^ (FULL if negate_right else 0)
          add(
            lhs & rhs,
            f"({'NOT ' if negate_left else ''}{left_name}) AND "
            f"({'NOT ' if negate_right else ''}{right_name})",
          )
  return candidates


def _majority_candidate_codes() -> dict[int, list[str]]:
  base = _columns()
  excluded = set(_candidate_codes()) | set(base.values()) | {0, FULL}
  candidates: dict[int, list[str]] = {}

  def add(code: int, provenance: str) -> None:
    code &= FULL
    code = min(code, code ^ FULL)
    if code in excluded:
      return
    candidates.setdefault(code, []).append(provenance)

  for names in itertools.combinations(tuple(base), 3):
    columns = tuple(base[name] for name in names)
    for signs in itertools.product((0, 1), repeat=3):
      values = tuple(
        column ^ (FULL if sign else 0)
        for column, sign in zip(columns, signs)
      )
      code = (
        (values[0] & values[1])
        | (values[0] & values[2])
        | (values[1] & values[2])
      )
      rendered = ", ".join(
        f"{'NOT ' if sign else ''}{name}"
        for name, sign in zip(names, signs)
      )
      add(code, f"MAJ({rendered})")
  return candidates


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("target", type=Path)
  parser.add_argument("--family", choices=("pair", "majority"), default="pair")
  parser.add_argument("--timeout", type=float, default=90.0)
  parser.add_argument("--solver-threads", type=int, default=4)
  parser.add_argument("--workers", type=int, default=12)
  parser.add_argument("--output-dir", type=Path, required=True)
  args = parser.parse_args()
  args.output_dir.mkdir(parents=True, exist_ok=True)
  candidates = (
    _candidate_codes() if args.family == "pair"
    else _majority_candidate_codes()
  )

  def run(item: tuple[int, list[str]]) -> dict:
    code, provenance = item
    stem = f"{code:016x}"
    output = args.output_dir / f"{stem}.json"
    log = args.output_dir / f"{stem}.log"
    command = [
      sys.executable, str(SOLVER), str(args.target),
      "--gauge-family", "affine-orbit", "--gauge-index", "0",
      "--companions", "2", "--known-truth-code", str(code),
      "--timeout", str(args.timeout), "--threads", str(args.solver_threads),
      "--output", str(output),
    ]
    started = time.monotonic()
    with log.open("w", encoding="utf-8") as stream:
      completed = subprocess.run(
        command, stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    record = json.loads(output.read_text(encoding="utf-8")) if output.exists() else {}
    result = {
      "truth_code": code, "truth_hex": stem, "provenance": provenance,
      "returncode": completed.returncode,
      "elapsed_seconds": time.monotonic() - started,
      "status": record.get("status", "missing"),
      "output": str(output), "log": str(log),
    }
    return result

  started = time.monotonic()
  results = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {executor.submit(run, item): item for item in candidates.items()}
    for future in as_completed(futures):
      result = future.result()
      results.append(result)
      if result["status"] == "sat":
        print("SAT " + json.dumps(result), flush=True)

  status_counts = {
    status: sum(result["status"] == status for result in results)
    for status in sorted({result["status"] for result in results})
  }
  summary = {
    "format": "cryptoqubo.dyadic-residual-composite-seed-portfolio.v1",
    "target": str(args.target), "candidate_count": len(candidates),
    "generation": (
      "signed pairwise AND-family plus XOR, output-complement canonical"
      if args.family == "pair" else
      "signed three-state majority/minority, excluding prior pair closure"
    ),
    "family": args.family,
    "timeout_per_task": args.timeout, "solver_threads": args.solver_threads,
    "workers": args.workers, "elapsed_seconds": time.monotonic() - started,
    "status_counts": status_counts,
    "results": sorted(results, key=lambda result: result["truth_code"]),
  }
  destination = args.output_dir / "summary.json"
  temporary = destination.with_suffix(".json.tmp")
  temporary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
  temporary.replace(destination)
  print(json.dumps({
    "candidate_count": len(candidates), "status_counts": status_counts,
    "elapsed_seconds": summary["elapsed_seconds"],
  }, indent=2))


if __name__ == "__main__":
  main()
