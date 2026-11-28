#!/usr/bin/env python3
"""Generate the exact five/six-input symmetric-constraint QUBO catalog."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.symmetric_qubo import (
  SymmetricPopcountQubo,
  popcount_accept_set_coefficient_two_qubo,
  popcount_accept_set_qubo,
  popcount_arithmetic_progression_qubo,
  popcount_interval_qubo,
  symmetric_gate_qubo,
)


DEFAULT_OUTPUT = ROOT / "sat_qubo/data/qubo_symmetric_popcount.json"
CAPS = (1, 2, 4, 8, 16, 32, 64, 128)


def _interval(values: tuple[int, ...]) -> tuple[int, int] | None:
  if not values:
    return None
  if values == tuple(range(values[0], values[-1] + 1)):
    return values[0], values[-1]
  return None


def _progression(values: tuple[int, ...]) -> tuple[int, int, int] | None:
  if len(values) < 2:
    return None
  step = values[1] - values[0]
  if all(right - left == step for left, right in zip(values, values[1:])):
    return values[0], values[-1], step
  return None


def _record(result: SymmetricPopcountQubo, family: str) -> dict:
  audit = result.audit()
  return {
    "family": family,
    **audit,
    "coefficients": list(result.encoding.coefficients or ()),
    "coefficient_order": "constant, linear, lexicographic quadratic pairs",
  }


def _pareto(records: list[dict]) -> list[dict]:
  unique = {}
  for record in records:
    key = (
      tuple(record["coefficients"]), tuple(record["input_complements"])
    )
    incumbent = unique.get(key)
    if incumbent is None or record["family"] < incumbent["family"]:
      unique[key] = record
  records = list(unique.values())
  frontier = []
  for candidate in records:
    dominated = any(
      other is not candidate
      and other["auxiliary_count"] <= candidate["auxiliary_count"]
      and other["max_abs_coefficient"] <= candidate["max_abs_coefficient"]
      and (
        other["auxiliary_count"] < candidate["auxiliary_count"]
        or other["max_abs_coefficient"] < candidate["max_abs_coefficient"]
        or (
          other["auxiliary_count"] == candidate["auxiliary_count"]
          and other["max_abs_coefficient"]
          == candidate["max_abs_coefficient"]
          and (other["nnz"], other["l1"])
          < (candidate["nnz"], candidate["l1"])
        )
      )
      for other in records
    )
    if not dominated:
      frontier.append(candidate)
  return sorted(frontier, key=lambda row: (
    row["auxiliary_count"], row["max_abs_coefficient"],
    row["nnz"], row["l1"], row["family"],
  ))


def build(widths=(5, 6)) -> dict:
  entries = []
  counts = {}
  for width in widths:
    width_counts = {"total": 0, "interval": 0, "progression": 0, "other": 0}
    for mask in range(1 << (width + 1)):
      accepted = tuple(
        weight for weight in range(width + 1) if (mask >> weight) & 1
      )
      candidates = [_record(
        popcount_accept_set_qubo(width, accepted), "arbitrary-accept-set"
      ), _record(
        popcount_accept_set_coefficient_two_qubo(width, accepted),
        "universal-coefficient-two",
      )]
      interval = _interval(accepted)
      progression = _progression(accepted)
      if interval is not None:
        width_counts["interval"] += 1
        lower, upper = interval
        candidates.append(_record(
          popcount_interval_qubo(width, lower, upper), "interval-min-label"
        ))
        for cap in CAPS:
          try:
            result = popcount_interval_qubo(
              width, lower, upper, coefficient_cap=cap
            )
          except ValueError:
            continue
          candidates.append(_record(result, f"interval-cap-{cap}"))
      if progression is not None:
        width_counts["progression"] += 1
        start, stop, step = progression
        candidates.append(_record(
          popcount_arithmetic_progression_qubo(
            width, start, stop, step
          ),
          "arithmetic-progression-min-label",
        ))
        for cap in CAPS:
          try:
            result = popcount_arithmetic_progression_qubo(
              width, start, stop, step, coefficient_cap=cap
            )
          except ValueError:
            continue
          candidates.append(_record(
            result, f"arithmetic-progression-cap-{cap}"
          ))
      if interval is None and progression is None:
        width_counts["other"] += 1
      width_counts["total"] += 1
      gate_result = symmetric_gate_qubo(width, accepted)
      entries.append({
        "input_count": width,
        "accept_mask": mask,
        "accepted_weights": list(accepted),
        "is_interval": interval is not None,
        "is_arithmetic_progression": progression is not None,
        "pareto": _pareto(candidates),
        "gate_relation_upper_bound": {
          **gate_result.audit(),
          "coefficients": list(gate_result.encoding.coefficients or ()),
          "coefficient_order": (
            "constant, linear, lexicographic quadratic pairs"
          ),
        },
      })
    counts[str(width)] = width_counts
  return {
    "format": "cryptoqubo.symmetric-popcount-constraint-catalog.v1",
    "scope": (
      "ideal constraints popcount(x) in K; output relations z=f(x) are a "
      "separate substitution-gadget catalog"
    ),
    "port_gauge": (
      "input_complements are free logical NOTs: physical p represents "
      "semantic 1-p on those ports"
    ),
    "selection_priority": "auxiliary count, max|Q|, nnz, L1",
    "counts": counts,
    "entries": entries,
  }


def summary(data: dict) -> str:
  lines = [
    "# Exact symmetric popcount constraints (generated; do not edit)",
    "# K is the accepted set of semantic popcounts; C lists complemented ports.",
  ]
  for width, counts in data["counts"].items():
    lines.append(
      f"# n={width} total={counts['total']} interval={counts['interval']} "
      f"AP={counts['progression']} other={counts['other']}"
    )
  for entry in data["entries"]:
    frontier = "; ".join(
      f"{row['family']}:aux={row['auxiliary_count']},"
      f"Q={row['max_abs_coefficient']},nnz={row['nnz']},"
      f"C={tuple(row['input_complements'])}"
      for row in entry["pareto"]
    )
    gate = entry["gate_relation_upper_bound"]
    lines.append(
      f"n={entry['input_count']} K={tuple(entry['accepted_weights'])} "
      f"interval={int(entry['is_interval'])} "
      f"AP={int(entry['is_arithmetic_progression'])} | {frontier} | "
      f"gate:aux={gate['auxiliary_count']},"
      f"Q={gate['max_abs_coefficient']},nnz={gate['nnz']}"
    )
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
  parser.add_argument("--widths", type=int, nargs="+", default=(5, 6))
  args = parser.parse_args()
  data = build(tuple(args.widths))
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  text_path = args.output.with_suffix(".txt")
  temporary = text_path.with_suffix(text_path.suffix + ".tmp")
  temporary.write_text(summary(data), encoding="utf-8")
  temporary.replace(text_path)
  print(f"wrote {len(data['entries'])} symmetric constraints to {args.output}")


if __name__ == "__main__":
  main()
