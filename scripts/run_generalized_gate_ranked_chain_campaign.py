#!/usr/bin/env python3
"""Run exact chain decisions for candidates from a radix-ranking JSON file."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))


def main() -> None:
  parser = argparse.ArgumentParser()
  parser.add_argument("ranking", type=Path)
  parser.add_argument("--modulus", type=int, required=True)
  parser.add_argument(
    "--relation", choices=("fixed_product", "square"), default="square"
  )
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--auxiliary-budget", type=int, required=True)
  parser.add_argument("--max-gates", type=int, required=True)
  parser.add_argument("--max-pairs", type=int, default=64)
  parser.add_argument("--workers", type=int, default=16)
  parser.add_argument("--timeout", type=float, default=600)
  parser.add_argument("--output-directory", type=Path, required=True)
  args = parser.parse_args()

  ranking_path = (
    args.ranking if args.ranking.is_absolute() else ROOT / args.ranking
  )
  payload = json.loads(ranking_path.read_text(encoding="utf-8"))
  candidates = []
  seen = set()
  for record in payload["ranked"]:
    pair = (
      tuple(record["input_basis"]), tuple(record["output_basis"])
    )
    if pair in seen:
      continue
    seen.add(pair)
    candidates.append((pair, record))
    if len(candidates) >= args.max_pairs:
      break

  directory = (
    args.output_directory if args.output_directory.is_absolute()
    else ROOT / args.output_directory
  )
  directory.mkdir(parents=True, exist_ok=True)
  campaign = {
    "format": "cryptoqubo.generalized-gate-ranked-chain-campaign",
    "ranking": ranking_path.relative_to(ROOT).as_posix(),
    "modulus": args.modulus,
    "relation": args.relation,
    "target": None if args.relation == "square" else args.target,
    "auxiliary_budget": args.auxiliary_budget,
    "max_gates": args.max_gates,
    "ranked_pairs": len(candidates),
  }
  (directory / "campaign.json").write_text(
    json.dumps(campaign, indent=2) + "\n", encoding="utf-8"
  )

  def run(job):
    number, ((left_basis, right_basis), ranking_record) = job
    output = directory / f"pair-{number:05d}.json"
    command = [
      sys.executable,
      str(ROOT / "scripts" / "search_generalized_gate_radix_chain.py"),
      str(args.modulus),
      "--left-basis", ",".join(map(str, left_basis)),
      "--right-basis", ",".join(map(str, right_basis)),
      "--relation", args.relation,
      "--target", str(args.target),
      "--max-gates", str(args.max_gates),
      "--auxiliary-budget", str(args.auxiliary_budget),
      "--output", str(output),
    ]
    try:
      completed = subprocess.run(
        command, cwd=ROOT, text=True, capture_output=True,
        timeout=args.timeout,
      )
      detail = completed.stdout.strip() or completed.stderr.strip()
      status = "process_failure"
    except subprocess.TimeoutExpired:
      return number, output, "timeout", "process-level timeout", ranking_record
    if output.exists():
      try:
        status = json.loads(
          output.read_text(encoding="utf-8")
        ).get("status", status)
      except (OSError, json.JSONDecodeError):
        pass
    return number, output, status, detail, ranking_record

  records = []
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = {
      executor.submit(run, job): job for job in enumerate(candidates)
    }
    for future in as_completed(futures):
      number, output, status, detail, ranking_record = future.result()
      record = {
        "number": number,
        "output": output.relative_to(ROOT).as_posix(),
        "status": status,
        "ranking": ranking_record,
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
