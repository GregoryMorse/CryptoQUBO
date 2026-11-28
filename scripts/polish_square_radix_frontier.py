#!/usr/bin/env python3
"""Polish several best radix certificates at each square-variable frontier."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def metrics(record: dict) -> tuple[int, int, int]:
  coefficients = tuple(map(int, record["coefficients"]))
  return (
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


def atomic_json(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("inputs", type=Path, nargs="+")
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--per-modulus", type=int, default=8)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--resume", action="store_true")
  args = parser.parse_args()
  if min(
      args.per_modulus, args.workers, args.threads, args.timeout
  ) <= 0:
    parser.error("limits must be positive")

  paths = sorted({
    path.resolve()
    for source in args.inputs
    for path in (
      source.rglob("*.jsonl") if source.is_dir() else [source]
    )
  })
  grouped: dict[int, dict[tuple, dict]] = {}
  malformed = 0
  for path in paths:
    for line in path.read_text(encoding="utf-8").splitlines():
      if not line.strip():
        continue
      try:
        record = json.loads(line)
        if (
            record.get("mode") != "square"
            or record.get("status") != "sat"
            or not record.get("coefficients")
        ):
          continue
        modulus = int(record["modulus"])
        key = (
          tuple(map(int, record["left_basis"])),
          tuple(map(int, record["right_basis"])),
        )
      except (KeyError, TypeError, ValueError, json.JSONDecodeError):
        malformed += 1
        continue
      incumbent = grouped.setdefault(modulus, {}).get(key)
      if incumbent is None or metrics(record) < metrics(incumbent):
        grouped[modulus][key] = record

  args.output.mkdir(parents=True, exist_ok=True)
  jobs = []
  selected_counts = {}
  for modulus, unique in sorted(grouped.items()):
    records = list(unique.values())
    minimum_variables = min(
      len(record["left_basis"]) + len(record["right_basis"])
      for record in records
    )
    records = [
      record for record in records
      if len(record["left_basis"]) + len(record["right_basis"])
      == minimum_variables
    ]
    # Diversify ties by radix before polishing; a bound-saturating incumbent
    # contains little information about the eventual exact max-|Q| optimum.
    records.sort(key=lambda record: (
      metrics(record), tuple(record["left_basis"]),
      tuple(record["right_basis"]),
    ))
    selected = records[:args.per_modulus]
    selected_counts[modulus] = len(selected)
    for index, record in enumerate(selected):
      source = args.output / f"square_n{modulus}_candidate_{index}.json"
      output = args.output / f"square_n{modulus}_candidate_{index}_polished.json"
      atomic_json(source, record)
      if args.resume and output.exists():
        try:
          if json.loads(output.read_text(encoding="utf-8")).get("status") == "sat":
            jobs.append((None, output, modulus, index))
            continue
        except (OSError, json.JSONDecodeError):
          pass
      command = [
        sys.executable, "scripts/polish_cached_modular_leaf.py",
        "--input", str(source), "--timeout", str(args.timeout),
        "--threads", str(args.threads), "--seed",
        str(modulus * 1000 + index), "--full", "--output", str(output),
      ]
      jobs.append((command, output, modulus, index))

  def run(job):
    command, output, modulus, index = job
    if command is None:
      return {"modulus": modulus, "index": index, "status": "resumed"}
    log = output.with_suffix(".log")
    with log.open("w", encoding="utf-8") as stream:
      completed = subprocess.run(
        command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
        check=False,
      )
    return {
      "modulus": modulus,
      "index": index,
      "status": "complete" if completed.returncode == 0 else "error",
      "returncode": completed.returncode,
      "output": str(output),
    }

  completed = []
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(run, job) for job in jobs]
    for future in as_completed(futures):
      row = future.result()
      completed.append(row)
      print(json.dumps(row), flush=True)
  manifest = {
    "format": "cryptoqubo.square-radix-polish-frontier.v1",
    "malformed": malformed,
    "selected_counts": selected_counts,
    "completed": sorted(completed, key=lambda row: (
      row["modulus"], row["index"]
    )),
  }
  atomic_json(args.output / "manifest.json", manifest)
  if any(row["status"] == "error" for row in completed):
    raise SystemExit("one or more square polishing jobs failed")


if __name__ == "__main__":
  main()
