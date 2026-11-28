#!/usr/bin/env python3
"""Summarize coefficient-bound scans without turning timeouts into proofs."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path


UNDECIDED = {
  "timeout", "survivor", "relaxation_timeout", "relaxation_survivor",
}


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def _family_key(summary: dict) -> tuple:
  return (
    str(summary["mode"]),
    int(summary["modulus"]),
    summary.get("target"),
    int(summary["width"]),
    int(summary["right_width"]),
    str(summary["basis_family"]),
    str(summary["right_basis_family"]),
    tuple(map(int, summary.get("boundary_offsets", ()))),
  )


def summarize(directory: Path) -> dict:
  grouped = defaultdict(lambda: defaultdict(dict))
  for path in directory.rglob("*.summary.json"):
    try:
      summary = json.loads(path.read_text(encoding="utf-8"))
      key = _family_key(summary)
      bound = int(summary["coefficient_bound"])
      shard = int(summary.get("shard_index", 0))
    except (KeyError, TypeError, ValueError, json.JSONDecodeError, OSError):
      continue
    grouped[key][bound][shard] = summary

  relations = []
  for key, by_bound in sorted(grouped.items()):
    mode, modulus, target, width, right_width, family, right_family, offsets = key
    bounds = []
    for bound, shards in sorted(by_bound.items()):
      shard_count = max(int(item.get("shards", 1)) for item in shards.values())
      complete_shards = set(shards) == set(range(shard_count))
      pair_count = max(int(item["pair_count"]) for item in shards.values())
      processed = sum(int(item.get("processed", 0)) for item in shards.values())
      statuses = defaultdict(int)
      for item in shards.values():
        for status, count in item.get("status_counts", {}).items():
          statuses[str(status)] += int(count)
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
      bounds.append({
        "bound": bound,
        "classification": classification,
        "sat_certificates": statuses["sat"],
        "fully_decided": fully_decided,
        "processed": processed,
        "pair_count": pair_count,
        "shards_present": len(shards),
        "shards_expected": shard_count,
        "status_counts": dict(sorted(statuses.items())),
      })

    by_number = {item["bound"]: item for item in bounds}
    unsat_through = 0
    while (
        unsat_through + 1 in by_number
        and by_number[unsat_through + 1]["classification"] == "unsat"
    ):
      unsat_through += 1
    sat_values = [
      item["bound"] for item in bounds if item["classification"] == "sat"
    ]
    upper = min(sat_values, default=None)
    exact_within_family = (
      upper is not None
      and all(
        value in by_number and by_number[value]["classification"] == "unsat"
        for value in range(1, upper)
      )
    )
    minimum_width = math.ceil(math.log2(modulus))
    global_scope = (
      mode == "product"
      and int(target) == 1
      and width == right_width == minimum_width
      and family == "complete-all"
      and right_family == "same"
    )
    relations.append({
      "mode": mode,
      "modulus": modulus,
      "target": target,
      "width": width,
      "right_width": right_width,
      "basis_family": family,
      "right_basis_family": right_family,
      "boundary_offsets": list(offsets),
      "global_minimum_width_scope": global_scope,
      "bounds": bounds,
      "proved_unsat_through": unsat_through,
      "maxQ_lower_bound": unsat_through + 1,
      "observed_sat_upper_bound": upper,
      "exact_minimum_within_family": upper if exact_within_family else None,
      "exact_global_minimum": upper if exact_within_family and global_scope else None,
    })
  return {
    "format": "cryptoqubo.modular-coefficient-ladder.v1",
    "normalization": (
      "primitive integer QUBO, valid representative energy zero, "
      "invalid energy at least one"
    ),
    "relations": relations,
  }


def render_text(payload: dict) -> str:
  lines = [
    "# Modular leaf coefficient-threshold ladder",
    "# exact=global only for complete-all minimum-width product families",
  ]
  for item in payload["relations"]:
    upper = item["observed_sat_upper_bound"]
    exact = item["exact_global_minimum"]
    family_exact = item["exact_minimum_within_family"]
    lines.append(
      f"mode={item['mode']} p={item['modulus']} target={item['target']} "
      f"width={item['width']}x{item['right_width']} "
      f"family={item['basis_family']}/{item['right_basis_family']} "
      f"bracket=[{item['maxQ_lower_bound']},"
      f"{upper if upper is not None else '?'}] "
      f"family_exact={family_exact if family_exact is not None else '?'} "
      f"global_exact={exact if exact is not None else '?'}"
    )
    lines.append("  " + " ".join(
      f"Q{bound['bound']}={bound['classification']}"
      for bound in item["bounds"]
    ))
  return "\n".join(lines) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("directory", type=Path)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  args = parser.parse_args()
  payload = summarize(args.directory)
  _atomic_write(args.json, json.dumps(payload, indent=2) + "\n")
  _atomic_write(args.text, render_text(payload))


if __name__ == "__main__":
  main()
