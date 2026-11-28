#!/usr/bin/env python3
"""Polish verified legacy one-shot leaves directly inside max-|Q| <= 2."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import glob
import json
from pathlib import Path
import subprocess
import sys


def canonical_key(row: dict) -> tuple:
  left = tuple(map(int, row["left_basis"]))
  right = tuple(map(int, row["right_basis"]))
  return tuple(sorted((left, right)))


def polish_one(task: tuple[int, dict, str, float]) -> dict:
  index, source, output_dir_string, timeout = task
  output_dir = Path(output_dir_string)
  source_path = output_dir / "sources" / f"candidate_{index}.json"
  result_path = output_dir / "results" / f"candidate_{index}.json"
  log_path = output_dir / "logs" / f"candidate_{index}.log"
  for directory in (source_path.parent, result_path.parent, log_path.parent):
    directory.mkdir(parents=True, exist_ok=True)
  source_path.write_text(json.dumps(source, indent=2) + "\n", encoding="utf-8")
  if not result_path.exists():
    command = [
      sys.executable, "scripts/polish_legacy_one_shot_global.py",
      str(source_path), "--timeout", str(timeout), "--threads", "1",
      "--max-only", "--coefficient-bound", "2", "--target-max", "2",
      "--output", str(result_path),
    ]
    with log_path.open("w", encoding="utf-8") as log:
      try:
        completed = subprocess.run(
          command, stdout=log, stderr=subprocess.STDOUT,
          timeout=timeout + 60, check=False,
        )
        return_code = completed.returncode
      except subprocess.TimeoutExpired:
        return_code = 124
  else:
    return_code = 0
  result = None
  if result_path.exists():
    try:
      result = json.loads(result_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
      result = None
  if result is not None and result.get("verified"):
    maximum = int(result["max_abs_coefficient"])
    if maximum <= 2:
      status = "sat"
    elif result.get("global_polish", {}).get("max_stage_status") == 3:
      status = "bounded_unsat"
    else:
      status = "unknown"
  else:
    status = "unknown"
  return {
    "index": index, "status": status, "return_code": return_code,
    "left_basis": source["left_basis"],
    "right_basis": source["right_basis"],
    "result": None if result is None else str(result_path),
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("input_glob")
  parser.add_argument("--output-dir", type=Path, required=True)
  parser.add_argument("--workers", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=120.0)
  args = parser.parse_args()

  unique: dict[tuple, dict] = {}
  input_path = Path(args.input_glob)
  filenames = (
    [str(path) for path in input_path.rglob("*.jsonl")]
    if input_path.is_dir()
    else glob.glob(args.input_glob, recursive=True)
  )
  for filename in filenames:
    with open(filename, encoding="utf-8") as stream:
      for line in stream:
        if not line.strip():
          continue
        row = json.loads(line)
        if row.get("status") != "sat" or not row.get("verified"):
          continue
        key = canonical_key(row)
        incumbent = unique.get(key)
        if incumbent is None or int(row["max_abs_coefficient"]) < int(
            incumbent["max_abs_coefficient"]
        ):
          unique[key] = row
  ordered = sorted(unique.values(), key=lambda row: (
    int(row["max_abs_coefficient"]), canonical_key(row)
  ))
  tasks = [
    (index, row, str(args.output_dir), args.timeout)
    for index, row in enumerate(ordered)
  ]
  records = []
  with ProcessPoolExecutor(max_workers=args.workers) as pool:
    futures = [pool.submit(polish_one, task) for task in tasks]
    for future in as_completed(futures):
      record = future.result()
      records.append(record)
      print(json.dumps(record), flush=True)
  records.sort(key=lambda row: row["index"])
  counts = {
    status: sum(row["status"] == status for row in records)
    for status in ("sat", "bounded_unsat", "unknown")
  }
  payload = {
    "format": "cryptoqubo.legacy-sat-pool-maxq2.v1",
    "input_glob": args.input_glob,
    "candidate_count": len(ordered), "counts": counts,
    "records": records,
  }
  args.output_dir.mkdir(parents=True, exist_ok=True)
  temporary = args.output_dir / "summary.json.tmp"
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output_dir / "summary.json")
  print(json.dumps({"candidate_count": len(ordered), "counts": counts}, indent=2))


if __name__ == "__main__":
  main()
