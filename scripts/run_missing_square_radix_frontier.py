#!/usr/bin/env python3
"""Search missing modular squares by increasing total radix width.

For each modulus, complete input bases and quadratic-residue output bases are
materialized once and shared by all shards.  Every width distribution at a
given total is exhausted before moving to the next total, and the modulus
stops after its first successful total-variable layer.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from scripts.audit_modular_semantic_widths import bit_width
from scripts.scan_modular_basis_pair_catalog import square_output_bases


def atomic_json(path: Path, payload) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def load_summary(path: Path) -> dict:
  return json.loads(path.read_text(encoding="utf-8"))


def run_command(command: list[str], log: Path) -> int:
  with log.open("w", encoding="utf-8") as stream:
    return subprocess.run(
      command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
      check=False,
    ).returncode


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum", type=int, default=2)
  parser.add_argument("--maximum", type=int, default=32)
  parser.add_argument("--modulus", type=int, action="append")
  parser.add_argument(
    "--include-cached", action="store_true",
    help="scan explicitly requested cached moduli as a controlled frontier",
  )
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--output", type=Path, required=True)
  parser.add_argument("--extra-total-width", type=int, default=2)
  parser.add_argument(
    "--input-expansion-only", action="store_true",
    help=(
      "above the minimum realizable layer, keep the square-output width "
      "fixed and put every extra radix variable on the input side"
    ),
  )
  parser.add_argument(
    "--stop-on-first-success", action="store_true",
    help=(
      "existence-first mode: share a sentinel across shards, stop the "
      "current width after the first verified SAT pair, and skip wider "
      "families"
    ),
  )
  parser.add_argument("--coefficient-bound", type=int, default=64)
  parser.add_argument("--maximum-shards", type=int, default=8)
  parser.add_argument("--pairs-per-shard", type=int, default=500)
  parser.add_argument("--relaxation-timeout", type=float, default=1.0)
  parser.add_argument("--integer-timeout", type=float, default=15.0)
  parser.add_argument("--rounding-trials", type=int, default=16)
  parser.add_argument("--rounding-timeout", type=float, default=0.5)
  parser.add_argument("--resume", action="store_true")
  args = parser.parse_args()
  if args.minimum < 2 or args.maximum < args.minimum:
    parser.error("require 2 <= minimum <= maximum")
  if args.extra_total_width < 0 or min(
      args.coefficient_bound, args.maximum_shards, args.pairs_per_shard
  ) <= 0:
    parser.error("bounds, shards, and pairs-per-shard must be positive")

  args.output.mkdir(parents=True, exist_ok=True)
  basis_dir = args.output / "bases"
  log_dir = args.output / "logs"
  basis_dir.mkdir(exist_ok=True)
  log_dir.mkdir(exist_ok=True)
  cache = load_modular_cache(args.cache)
  requested = (
    sorted(set(args.modulus)) if args.modulus else
    list(range(args.minimum, args.maximum + 1))
  )
  moduli = [
    n for n in requested
    if args.include_cached or (n, -1, True) not in cache
  ]
  manifest = {
    "format": "cryptoqubo.missing-square-radix-frontier.v1",
    "priority": ["total_variables", "max_abs_coefficient", "nnz", "l1"],
    "coefficient_bound": args.coefficient_bound,
    "requested_moduli": requested,
    "include_cached": args.include_cached,
    "input_expansion_only": args.input_expansion_only,
    "stop_on_first_success": args.stop_on_first_success,
    "skipped_cached_moduli": [n for n in requested if n not in moduli],
    "moduli": [],
  }

  for modulus in moduli:
    input_minimum = bit_width(modulus)
    residues = {value * value % modulus for value in range(modulus)}
    output_information = bit_width(len(residues))
    output_minimum = output_information
    while True:
      right_path = (
        basis_dir / f"n{modulus}_square_output_w{output_minimum}.json"
      )
      if right_path.exists() and args.resume:
        right_bases = json.loads(right_path.read_text(encoding="utf-8"))
      else:
        right_bases = square_output_bases(
          modulus, output_minimum, "modular-cover"
        )
        atomic_json(right_path, right_bases)
      if right_bases:
        break
      output_minimum += 1
      if output_minimum > input_minimum + args.extra_total_width + 2:
        raise RuntimeError(
          f"no realizable square-output radix found for n={modulus}"
        )
    first_total = input_minimum + output_minimum
    modulus_row = {
      "modulus": modulus,
      "quadratic_residue_count": len(residues),
      "input_minimum": input_minimum,
      "output_information_bound": output_information,
      "output_minimum_realizable": output_minimum,
      "families": [],
      "first_success_total": None,
    }
    print(
      f"n={modulus} |QR|={len(residues)} starting_total={first_total}",
      flush=True,
    )
    for total_width in range(
        first_total, first_total + args.extra_total_width + 1
    ):
      total_successes = 0
      for left_width in range(input_minimum, total_width + 1):
        right_width = total_width - left_width
        if right_width < output_minimum:
          continue
        if (
          args.input_expansion_only
          and total_width > first_total
          and right_width != output_minimum
        ):
          continue
        left_path = basis_dir / f"n{modulus}_input_w{left_width}.json"
        right_path = basis_dir / f"n{modulus}_square_output_w{right_width}.json"
        if left_path.exists() and args.resume:
          left_bases = json.loads(left_path.read_text(encoding="utf-8"))
        else:
          left_bases = list(
            find_valid_bases(modulus, left_width, nowrap=True)
          )
          atomic_json(left_path, left_bases)
        if right_path.exists() and args.resume:
          right_bases = json.loads(right_path.read_text(encoding="utf-8"))
        else:
          right_bases = square_output_bases(
            modulus, right_width, "modular-cover"
          )
          atomic_json(right_path, right_bases)
        pair_count = len(left_bases) * len(right_bases)
        family = {
          "left_width": left_width,
          "right_width": right_width,
          "total_width": total_width,
          "left_basis_count": len(left_bases),
          "right_basis_count": len(right_bases),
          "pair_count": pair_count,
          "shards": 0,
          "successes": 0,
          "complete": True,
          "fully_decided": True,
        }
        modulus_row["families"].append(family)
        if pair_count == 0:
          print(
            f"  {left_width}x{right_width}: no radix pairs", flush=True
          )
          continue
        shards = min(
          args.maximum_shards,
          max(1, math.ceil(pair_count / args.pairs_per_shard)),
        )
        family["shards"] = shards
        prefix_base = (
          args.output /
          f"square_n{modulus}_{left_width}x{right_width}_q"
          f"{args.coefficient_bound}"
        )
        stop_file = Path(f"{prefix_base}.first_sat.json")
        if stop_file.exists() and not args.resume:
          stop_file.unlink()
        tasks = []
        for shard in range(shards):
          prefix = Path(f"{prefix_base}_s{shard}")
          summary = prefix.with_suffix(".summary.json")
          if args.resume and summary.exists():
            payload = load_summary(summary)
            if payload.get("complete"):
              tasks.append((None, summary, None))
              continue
          command = [
            sys.executable, "scripts/scan_modular_basis_pair_catalog.py",
            str(modulus), "--mode", "square",
            "--width", str(left_width), "--right-width", str(right_width),
            "--basis-file", str(left_path),
            "--right-basis-file", str(right_path),
            "--right-basis-family", "modular-cover",
            "--coefficient-bound", str(args.coefficient_bound),
            "--relaxation-timeout", str(args.relaxation_timeout),
            "--integer-timeout", str(args.integer_timeout),
            "--rounding-trials", str(args.rounding_trials),
            "--rounding-timeout", str(args.rounding_timeout),
            "--polish-timeout", "0", "--resume",
            "--shards", str(shards), "--shard-index", str(shard),
            "--seed", str(modulus * 100_000 + total_width * 100 + shard),
            "--output-prefix", str(prefix),
          ]
          if args.stop_on_first_success:
            command.extend(["--stop-file", str(stop_file)])
          tasks.append((command, summary, log_dir / f"{prefix.name}.log"))
        failures = 0
        with ThreadPoolExecutor(max_workers=shards) as pool:
          futures = {
            pool.submit(run_command, command, log): (summary, command)
            for command, summary, log in tasks if command is not None
          }
          for future in as_completed(futures):
            if future.result() != 0:
              failures += 1
        summaries = []
        for _command, summary, _log in tasks:
          if summary.exists():
            summaries.append(load_summary(summary))
          else:
            failures += 1
        family["successes"] = sum(
          int(summary.get("successes", 0)) for summary in summaries
        )
        family["complete"] = failures == 0 and all(
          summary.get("complete") for summary in summaries
        )
        family["fully_decided"] = family["complete"] and all(
          summary.get("fully_decided") for summary in summaries
        )
        total_successes += family["successes"]
        print(
          f"  {left_width}x{right_width}: pairs={pair_count} "
          f"sat={family['successes']} complete={family['complete']} "
          f"fully_decided={family['fully_decided']}",
          flush=True,
        )
        if not family["complete"]:
          atomic_json(args.output / "manifest.json", manifest)
          raise SystemExit(
            f"incomplete square family n={modulus} "
            f"{left_width}x{right_width}"
          )
        if args.stop_on_first_success and family["successes"]:
          break
      if total_successes:
        modulus_row["first_success_total"] = total_width
        break
    manifest["moduli"].append(modulus_row)
    atomic_json(args.output / "manifest.json", manifest)

  atomic_json(args.output / "manifest.json", manifest)
  (args.output / "CAMPAIGN_COMPLETE").write_text(
    "complete\n", encoding="utf-8"
  )
  print(json.dumps({
    "moduli": len(moduli),
    "closed": sum(
      row["first_success_total"] is not None for row in manifest["moduli"]
    ),
    "output": str(args.output),
  }), flush=True)


if __name__ == "__main__":
  main()
