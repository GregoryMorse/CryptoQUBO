#!/usr/bin/env python3
"""Selectively retry undecided basis-pair outcomes with stronger limits."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys


def command_for(summary_path: Path, args) -> list[str] | None:
  summary = json.loads(summary_path.read_text(encoding="utf-8"))
  if (
      not summary.get("complete", False)
      and not getattr(args, "include_incomplete", False)
  ):
    return None
  counts = summary.get("status_counts", {})
  if not any(counts.get(status, 0) for status in args.statuses):
    return None
  prefix = Path(str(summary_path)[:-len(".summary.json")])
  command = [
    sys.executable, str(args.scanner), str(summary["modulus"]),
    "--mode", summary["mode"],
    "--width", str(summary["width"]),
    "--basis-family", summary.get("basis_family", "complete-all"),
    "--boundary-offsets", ",".join(map(str, summary.get(
      "boundary_offsets", (0, 1)
    ))),
    "--right-width", str(summary.get("right_width", summary["width"])),
    "--right-basis-family", summary.get("right_basis_family", "same"),
    "--shards", str(summary.get("shards", 1)),
    "--shard-index", str(summary.get("shard_index", 0)),
    "--coefficient-bound", str(
      summary["coefficient_bound"]
      if args.coefficient_bound is None
      else args.coefficient_bound
    ),
    "--relaxation-timeout", str(args.relaxation_timeout),
    "--integer-timeout", str(args.integer_timeout),
    "--polish-timeout", str(args.polish_timeout),
    "--retry-statuses", ",".join(args.statuses),
    "--resume", "--output-prefix", str(prefix),
  ]
  if summary["mode"] == "product":
    command.extend(("--target", str(summary["target"])))
  return command


def run(command: list[str]) -> tuple[str, int]:
  prefix = Path(command[command.index("--output-prefix") + 1])
  log = prefix.with_suffix(".retry.log")
  with log.open("a", encoding="utf-8") as stream:
    completed = subprocess.run(
      command, stdout=stream, stderr=subprocess.STDOUT, check=False
    )
  return str(prefix), completed.returncode


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument(
    "--scanner", type=Path,
    default=Path(__file__).with_name("scan_modular_basis_pair_catalog.py"),
  )
  parser.add_argument("--statuses", type=lambda value: tuple(value.split(",")),
                      default=("timeout", "survivor"))
  parser.add_argument("--workers", type=int, default=32)
  parser.add_argument("--include-incomplete", action="store_true")
  parser.add_argument(
    "--coefficient-bound", type=int,
    help=(
      "override the original scan bound; by default each retry preserves "
      "the coefficient_bound recorded in its summary"
    ),
  )
  parser.add_argument("--relaxation-timeout", type=float, default=5.0)
  parser.add_argument("--integer-timeout", type=float, default=60.0)
  parser.add_argument("--polish-timeout", type=float, default=0.0)
  args = parser.parse_args()

  commands = [
    command
    for path in sorted(args.directory.glob("*.summary.json"))
    if (command := command_for(path, args)) is not None
  ]
  failures = 0
  with ThreadPoolExecutor(max_workers=args.workers) as executor:
    futures = [executor.submit(run, command) for command in commands]
    for future in as_completed(futures):
      prefix, returncode = future.result()
      failures += returncode != 0
      print(json.dumps({"prefix": prefix, "returncode": returncode}), flush=True)
  print(json.dumps({"retried_scans": len(commands), "failures": failures}))
  if failures:
    raise SystemExit(1)


if __name__ == "__main__":
  main()
