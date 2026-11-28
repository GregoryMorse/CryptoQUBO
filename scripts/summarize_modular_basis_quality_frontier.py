#!/usr/bin/env python3
"""Certify the lexicographic quality frontier of minimum-width prime leaves."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path


UNDECIDED = {
  "timeout", "survivor", "relaxation_timeout", "relaxation_survivor",
}


def pair_key(record: dict) -> tuple:
  left = tuple(map(int, record["left_basis"]))
  right = tuple(map(int, record["right_basis"]))
  return min((left, right), (right, left))


def fully_polished(record: dict) -> bool:
  polish = record.get("polish") or {}
  return all(polish.get(name) for name in (
    "max_abs_optimal", "support_optimal", "l1_optimal",
  ))


def quality(record: dict) -> tuple[int, int, int]:
  coefficients = tuple(map(int, record["coefficients"]))
  return (
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


def atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  args = parser.parse_args()

  summaries = defaultdict(dict)
  for path in args.directory.rglob("*.summary.json"):
    try:
      summary = json.loads(path.read_text(encoding="utf-8"))
      bound = int(summary["coefficient_bound"])
      modulus = int(summary["modulus"])
    except (KeyError, TypeError, ValueError, json.JSONDecodeError, OSError):
      continue
    if not (
        summary.get("mode") == "product"
        and int(summary.get("target", -1)) == 1
        and summary.get("basis_family") == "complete-all"
        and summary.get("right_basis_family") == "same"
        and int(summary["width"]) == int(summary["right_width"])
    ):
      continue
    summaries[(modulus, bound)][int(summary.get("shard_index", 0))] = summary

  records = defaultdict(dict)
  polished = {}
  for path in args.directory.rglob("*.jsonl"):
    for line in path.read_text(encoding="utf-8").splitlines():
      try:
        record = json.loads(line)
        if (
            record.get("mode") != "product"
            or int(record.get("target", -1)) != 1
            or record.get("status", "sat") != "sat"
            or not record.get("coefficients")
        ):
          continue
        modulus = int(record["modulus"])
        key = pair_key(record)
      except (KeyError, TypeError, ValueError, json.JSONDecodeError):
        continue
      if "coefficient_bound" in record and "pair_index" in record:
        bound = int(record["coefficient_bound"])
        incumbent = records[(modulus, bound)].get(key)
        if incumbent is None or quality(record) < quality(incumbent):
          records[(modulus, bound)][key] = record
      incumbent = polished.get((modulus, key))
      candidate_rank = (quality(record), 0 if fully_polished(record) else 1)
      incumbent_rank = (
        (quality(incumbent), 0 if fully_polished(incumbent) else 1)
        if incumbent is not None else None
      )
      if incumbent_rank is None or candidate_rank < incumbent_rank:
        polished[(modulus, key)] = record

  moduli = sorted({modulus for modulus, _bound in summaries})
  report = {
    "format": "cryptoqubo.minimum-width-basis-quality-frontier.v1",
    "priority": ["total_variables", "maxQ", "nnz", "L1"],
    "relations": [],
  }
  text = [
    "# Exact minimum-width prime-product quality frontier",
    "# priority=(total_variables,maxQ,nnz,L1)",
  ]
  for modulus in moduli:
    width = (modulus - 1).bit_length()
    bounds = {}
    for (candidate_modulus, bound), shards in summaries.items():
      if candidate_modulus != modulus:
        continue
      shard_count = max(int(item.get("shards", 1)) for item in shards.values())
      complete_shards = set(shards) == set(range(shard_count))
      pair_count = max(int(item["pair_count"]) for item in shards.values())
      processed = sum(int(item.get("processed", 0)) for item in shards.values())
      statuses = defaultdict(int)
      for item in shards.values():
        for status, count in item.get("status_counts", {}).items():
          statuses[status] += int(count)
      fully_decided = (
        complete_shards
        and processed == pair_count
        and not any(statuses[status] for status in UNDECIDED)
      )
      classification = (
        "sat" if statuses["sat"]
        else "unsat" if fully_decided
        else "unknown"
      )
      bounds[bound] = {
        "bound": bound,
        "pair_count": pair_count,
        "processed": processed,
        "sat": statuses["sat"],
        "fully_decided": fully_decided,
        "classification": classification,
        "status_counts": dict(sorted(statuses.items())),
      }

    observed_sat_bounds = [
      bound for bound, item in bounds.items()
      if item["sat"]
    ]
    optimum = min(observed_sat_bounds, default=None)
    maxq_proved = (
      optimum is not None
      and all(
        bound in bounds
        and bounds[bound]["classification"] == "unsat"
        for bound in range(1, optimum)
      )
    )
    proved_unsat_through = 0
    while (
        proved_unsat_through + 1 in bounds
        and bounds[proved_unsat_through + 1]["classification"] == "unsat"
    ):
      proved_unsat_through += 1
    optimum_keys = (
      set(records.get((modulus, optimum), {})) if optimum is not None else set()
    )
    exact_records = [
      polished[(modulus, key)]
      for key in optimum_keys
      if (modulus, key) in polished and fully_polished(polished[(modulus, key)])
    ]
    all_optimum_pairs_polished = (
      optimum is not None
      and len(optimum_keys) == bounds[optimum]["sat"]
      and len(exact_records) == len(optimum_keys)
    )
    best = min(exact_records, key=quality) if exact_records else None
    relation = {
      "modulus": modulus,
      "target": 1,
      "operand_width": width,
      "total_variables": 2 * width,
      "symmetry": "unordered operand-basis pairs",
      "bounds": [bounds[bound] for bound in sorted(bounds)],
      "proved_unsat_through": proved_unsat_through,
      "maxQ_lower_bound": proved_unsat_through + 1,
      "observed_sat_upper_bound": optimum,
      "optimal_maxQ": optimum if maxq_proved else None,
      "maxQ_global_optimal": maxq_proved,
      "optimal_bound_sat_pairs": len(optimum_keys),
      "fully_lex_polished_optimal_bound_pairs": len(exact_records),
      "global_lex_optimal": maxq_proved and all_optimum_pairs_polished,
    }
    if best is not None:
      relation["best_quality"] = quality(best)
      relation["left_basis"] = best["left_basis"]
      relation["right_basis"] = best["right_basis"]
      relation["coefficients"] = best["coefficients"]
    report["relations"].append(relation)
    text.append(
      f"p={modulus} vars={2 * width} maxQ="
      f"{optimum if maxq_proved else '?'} "
      f"bracket=[{proved_unsat_through + 1},"
      f"{optimum if optimum is not None else '?'}] "
      f"sat_at_opt={len(optimum_keys)} "
      f"lex_polished={len(exact_records)}/{len(optimum_keys)} "
      f"global_lex_opt={'yes' if relation['global_lex_optimal'] else 'no'}"
    )

  atomic_write(args.json, json.dumps(report, indent=2) + "\n")
  atomic_write(args.text, "\n".join(text) + "\n")


if __name__ == "__main__":
  main()
