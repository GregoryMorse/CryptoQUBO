#!/usr/bin/env python3
"""Plan compact zero-auxiliary modular-square radix scans.

The information bound ``ceil(log2(|QR(n)|))`` does not guarantee that the
quadratic residues are the image of a zero-offset subset-sum radix of that
width.  This script measures the first *realizable* output width, counts the
corresponding radix families, and lists total-width frontiers in the order in
which an exhaustive campaign should scan them.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.factoring_qubo import find_valid_bases
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from compiler.quadratic_residue_cover_bounds import output_width_lower_bound
def information_width(cardinality: int) -> int:
  return 0 if cardinality <= 1 else (cardinality - 1).bit_length()


def capped_count(values, limit: int) -> tuple[int, bool]:
  count = sum(1 for _ in itertools.islice(values, limit + 1))
  return min(count, limit), count > limit


def basis_count(modulus: int, width: int, limit: int) -> tuple[int, bool]:
  return capped_count(
    find_valid_bases(modulus, width, nowrap=True), limit
  )


def output_basis_count(
    modulus: int, width: int, limit: int,
) -> tuple[int, bool]:
  if width < output_width_lower_bound(modulus):
    return 0, False
  residues = {value * value % modulus for value in range(modulus)}
  bases = (
    tuple(map(int, basis))
    for basis in find_valid_bases(
      modulus, width, cover=residues, nowrap=False
    )
    if all(int(weight) % modulus for weight in basis)
  )
  return capped_count(bases, limit)


def quality(entry) -> tuple[int, int, int]:
  coefficients = tuple(map(int, entry[6]))
  return (
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--minimum", type=int, default=2)
  parser.add_argument("--maximum", type=int, default=32)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--missing-extra", type=int, default=2,
    help="extra input widths to plan when the square is absent from the cache",
  )
  parser.add_argument(
    "--incumbent-extra", type=int, default=0,
    help="extra total widths beyond an incumbent to retain (normally zero)",
  )
  parser.add_argument(
    "--count-limit", type=int, default=20_000,
    help="cap planning counts; the exhaustive scanner later computes totals",
  )
  parser.add_argument(
    "--json", type=Path,
    default=Path(
      "research_results/fixed_modular_qubo/"
      "square_radix_frontier_plan.json"
    ),
  )
  parser.add_argument(
    "--text", type=Path,
    default=Path(
      "research_results/fixed_modular_qubo/"
      "square_radix_frontier_plan.txt"
    ),
  )
  args = parser.parse_args()
  if args.minimum < 2 or args.maximum < args.minimum:
    parser.error("require 2 <= minimum <= maximum")

  cache = load_modular_cache(args.cache)
  rows = []
  jobs = []
  for modulus in range(args.minimum, args.maximum + 1):
    print(f"planning n={modulus}", file=sys.stderr, flush=True)
    residues = {value * value % modulus for value in range(modulus)}
    input_information = information_width(modulus)
    output_information = information_width(len(residues))

    input_counts: dict[int, tuple[int, bool]] = {}
    input_width = input_information
    while True:
      input_counts[input_width] = basis_count(
        modulus, input_width, args.count_limit
      )
      if input_counts[input_width][0]:
        break
      input_width += 1
    minimum_input_width = input_width

    output_counts: dict[int, tuple[int, bool]] = {}
    output_width = max(output_information, output_width_lower_bound(modulus))
    # Width ceil(log2(n)) always has at least the ordinary complete radix, so
    # this guard is generous while keeping malformed enumerators fail-closed.
    maximum_output_width = input_information + 2
    while output_width <= maximum_output_width:
      output_counts[output_width] = output_basis_count(
        modulus, output_width, args.count_limit
      )
      if output_counts[output_width][0]:
        break
      output_width += 1
    if output_width > maximum_output_width:
      raise RuntimeError(
        f"no quadratic-residue output radix found for n={modulus} through "
        f"width {maximum_output_width}"
      )
    minimum_output_width = output_width

    entry = cache.get((modulus, -1, True))
    if entry is None:
      incumbent_widths = None
      incumbent_total = None
      incumbent_quality = None
      maximum_total = (
        minimum_input_width + minimum_output_width + args.missing_extra
      )
    else:
      incumbent_widths = [len(entry[2]), len(entry[4])]
      incumbent_total = sum(incumbent_widths) + len(entry[7])
      incumbent_quality = quality(entry)
      maximum_total = incumbent_total + args.incumbent_extra

    minimum_total = minimum_input_width + minimum_output_width
    modulus_jobs = []
    for total_width in range(minimum_total, maximum_total + 1):
      # Prefer spending every extra variable on the input while retaining the
      # smallest realizable output image.  This is the family that found the
      # n=15 5x3 leaf; wider-output distributions are a later fallback and can
      # be combinatorially much larger merely to enumerate.
      left_width = total_width - minimum_output_width
      right_width = minimum_output_width
      if left_width not in input_counts:
        input_counts[left_width] = basis_count(
          modulus, left_width, args.count_limit
        )
      left_count, left_capped = input_counts[left_width]
      right_count, right_capped = output_counts[right_width]
      if not left_count or not right_count:
        continue
      pair_count = left_count * right_count
      job = {
        "modulus": modulus,
        "left_width": left_width,
        "right_width": right_width,
        "total_width": total_width,
        "left_basis_count": left_count,
        "right_basis_count": right_count,
        "left_basis_count_capped": left_capped,
        "right_basis_count_capped": right_capped,
        "pair_count_lower_bound": pair_count,
        "pair_count_capped": left_capped or right_capped,
        "beats_incumbent_variables": (
          incumbent_total is None or total_width < incumbent_total
        ),
        "matches_incumbent_variables": total_width == incumbent_total,
      }
      modulus_jobs.append(job)
      jobs.append(job)

    rows.append({
      "modulus": modulus,
      "quadratic_residue_count": len(residues),
      "information_widths": [input_information, output_information],
      "minimum_realizable_widths": [
        minimum_input_width, minimum_output_width
      ],
      "output_information_gap": minimum_output_width - output_information,
      "incumbent_widths": incumbent_widths,
      "incumbent_total_variables": incumbent_total,
      "incumbent_quality": incumbent_quality,
      "jobs": modulus_jobs,
    })

  jobs.sort(key=lambda job: (
    job["total_width"], job["modulus"], job["pair_count_lower_bound"],
    job["left_width"], job["right_width"],
  ))
  payload = {
    "format": "cryptoqubo.square-radix-frontier-plan.v1",
    "note": (
      "minimum_realizable_widths are zero-offset subset-sum radix cover "
      "bounds, not QUBO-feasibility claims"
    ),
    "minimum": args.minimum,
    "maximum": args.maximum,
    "rows": rows,
    "jobs": jobs,
  }
  args.json.parent.mkdir(parents=True, exist_ok=True)
  args.json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

  lines = [
    "# Modular-square compact radix frontier",
    "# priority=(total_variables,maxQ,nnz,L1); aux=0 scans only",
    "# info is necessary; realizable is the first zero-offset radix cover",
  ]
  for row in rows:
    incumbent = (
      "missing" if row["incumbent_total_variables"] is None else
      f"{tuple(row['incumbent_widths'])} total={row['incumbent_total_variables']} "
      f"quality={tuple(row['incumbent_quality'])}"
    )
    lines.append(
      f"n={row['modulus']} |QR|={row['quadratic_residue_count']} "
      f"info={tuple(row['information_widths'])} "
      f"realizable={tuple(row['minimum_realizable_widths'])} "
      f"incumbent={incumbent}"
    )
    for job in row["jobs"]:
      flags = []
      if job["beats_incumbent_variables"]:
        flags.append("beats-vars")
      if job["matches_incumbent_variables"]:
        flags.append("same-vars")
      label = ",".join(flags) if flags else "tradeoff"
      lines.append(
        f"  {job['left_width']}x{job['right_width']} "
        f"pairs{'>' if job['pair_count_capped'] else ''}="
        f"{job['pair_count_lower_bound']} "
        f"bases={job['left_basis_count']}x{job['right_basis_count']} "
        f"{label}"
      )
  args.text.write_text("\n".join(lines) + "\n", encoding="utf-8")
  print(json.dumps({
    "moduli": len(rows),
    "jobs": len(jobs),
    "missing": sum(row["incumbent_total_variables"] is None for row in rows),
    "output_information_gaps": sum(row["output_information_gap"] > 0 for row in rows),
    "json": str(args.json),
    "text": str(args.text),
  }))


if __name__ == "__main__":
  main()
