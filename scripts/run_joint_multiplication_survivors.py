#!/usr/bin/env python3
"""Run full exact MILPs on survivors of a multiplication root-bound filter."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("manifest", type=Path)
  parser.add_argument("--limit", type=int, default=8)
  parser.add_argument("--workers", type=int, default=8)
  parser.add_argument("--threads-per-worker", type=int, default=12)
  parser.add_argument("--timeout", type=float, default=900)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=10)
  parser.add_argument(
    "--required-margin", type=float, default=1e-4,
    help=(
      "normalized separation required in the pure-feasibility model; "
      "larger values prioritize lower-coefficient certificates"
    ),
  )
  parser.add_argument(
    "--selection", choices=("diverse", "bound"), default="diverse",
    help="interleave input-radix families or use the raw root-bound order",
  )
  parser.add_argument("--results", type=Path, required=True)
  args = parser.parse_args()
  source = json.loads(args.manifest.read_text(encoding="utf-8"))
  ranked = sorted(
    source.get("survivors", ()),
    key=lambda item: (
      -float(item.get("best_bound") or 0.0),
      float(item.get("runtime") or float("inf")),
      item["name"],
    ),
  )
  if args.selection == "diverse":
    families: dict[str, list[dict]] = {}
    for survivor in ranked:
      match = re.search(r"-l([0-9-]+)-r", survivor["name"])
      family = match.group(1) if match else survivor["name"]
      families.setdefault(family, []).append(survivor)
    survivors = []
    depth = 0
    while len(survivors) < args.limit:
      added = False
      for family in sorted(
          families,
          key=lambda item: -float(families[item][0].get("best_bound") or 0.0),
      ):
        if depth < len(families[family]):
          survivors.append(families[family][depth])
          added = True
          if len(survivors) == args.limit:
            break
      if not added:
        break
      depth += 1
  else:
    survivors = ranked[:args.limit]
  source_directory = args.manifest.parent
  args.results.mkdir(parents=True, exist_ok=True)
  python = ROOT / ".venv" / "bin" / "python"
  if not python.exists():
    python = Path(sys.executable)
  environment = os.environ.copy()
  environment.update({
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
  })

  def run(index, survivor):
    source_checkpoint = source_directory / f"{survivor['name']}.json"
    candidate = json.loads(source_checkpoint.read_text(encoding="utf-8"))
    checkpoint = args.results / f"{survivor['name']}.json"
    log = args.results / f"{survivor['name']}.log"
    command = [
      str(python), "scripts/search_radix_multiplication_joint_milp.py",
      "--first-maximum", str(candidate["first_maximum"]),
      "--second-maximum", str(candidate["second_maximum"]),
      "--first-basis", ",".join(map(str, candidate["first_basis"])),
      "--second-basis", ",".join(map(str, candidate["second_basis"])),
      "--output-basis", ",".join(map(str, candidate["output_basis"])),
      "--timeout", str(args.timeout),
      "--threads", str(args.threads_per_worker),
      "--soft-memory-limit-gb", str(args.soft_memory_limit_gb),
      "--required-margin", str(args.required_margin),
      "--heuristics", "1.0",
      "--seed", str(41001 + index),
      "--checkpoint", str(checkpoint),
    ]
    with log.open("ab") as stream:
      result = subprocess.run(
        command, cwd=ROOT, env=environment,
        stdout=stream, stderr=subprocess.STDOUT, check=False,
      )
    payload = (
      json.loads(checkpoint.read_text(encoding="utf-8"))
      if checkpoint.exists() else {"status": "process_failure"}
    )
    return survivor["name"], result.returncode, payload

  records = []
  manifest = args.results / "manifest.json"
  with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futures = {
      pool.submit(run, index, survivor): survivor
      for index, survivor in enumerate(survivors)
    }
    for future in as_completed(futures):
      name, returncode, payload = future.result()
      record = {
        "name": name,
        "returncode": returncode,
        "status": payload.get("status"),
        "normalized_margin": payload.get("normalized_margin"),
        "runtime": payload.get("runtime"),
        "nodes": payload.get("nodes"),
        "maximum_coefficient": max(
          (abs(int(value)) for value in payload.get("coefficients", ())),
          default=None,
        ),
      }
      records.append(record)
      print(json.dumps(record), flush=True)
      save(manifest, {
        "relation": "direct-joint-multiplication-survivors",
        "source": str(args.manifest),
        "jobs": len(survivors),
        "completed": sorted(records, key=lambda item: item["name"]),
      })


if __name__ == "__main__":
  main()
