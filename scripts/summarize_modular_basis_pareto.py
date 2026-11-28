#!/usr/bin/env python3
"""Summarize variable/coefficient/sparsity Pareto points in a basis catalog."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
from typing import Iterable, Mapping


def metrics(record: Mapping) -> tuple[int, int, int, int]:
  coefficients = tuple(map(int, record["coefficients"]))
  auxiliary = int(record.get("auxiliary_bits", 0))
  return (
    len(record["left_basis"]) + len(record["right_basis"]) + auxiliary,
    max(map(abs, coefficients), default=0),
    sum(value != 0 for value in coefficients),
    sum(map(abs, coefficients)),
  )


def dominates(first: tuple[int, ...], second: tuple[int, ...]) -> bool:
  return all(left <= right for left, right in zip(first, second)) and any(
    left < right for left, right in zip(first, second)
  )


def pareto_metric_points(records: Iterable[Mapping]) -> tuple[tuple[int, ...], ...]:
  points = sorted({metrics(record) for record in records})
  return tuple(
    point for point in points
    if not any(dominates(other, point) for other in points)
  )


def summarize_records(records: Iterable[Mapping]) -> dict:
  grouped = defaultdict(list)
  for record in records:
    if (
        record.get("status", "sat") != "sat"
        or record.get("mode") != "product"
        or int(record.get("target", -1)) != 1
        or not record.get("coefficients")
    ):
      continue
    grouped[int(record["modulus"])].append(record)

  relations = []
  for modulus, candidates in sorted(grouped.items()):
    minimum = min(candidates, key=lambda record: (metrics(record), (
      tuple(record["left_basis"]), tuple(record["right_basis"])
    )))
    lowq = [record for record in candidates if metrics(record)[1] <= 2]
    lowq_best = min(lowq, key=lambda record: (metrics(record), (
      tuple(record["left_basis"]), tuple(record["right_basis"])
    ))) if lowq else None
    minimum_metrics = metrics(minimum)
    relation = {
      "modulus": modulus,
      "target": 1,
      "minimum_observed": {
        "metrics": list(minimum_metrics),
        "left_basis": minimum["left_basis"],
        "right_basis": minimum["right_basis"],
      },
      "maxQ2_minimum_observed": None,
      "observed_e2_upper_bound": None,
      "pareto_metrics": [
        list(point) for point in pareto_metric_points(candidates)
      ],
      "certificate_count": len(candidates),
    }
    if lowq_best is not None:
      lowq_metrics = metrics(lowq_best)
      relation["maxQ2_minimum_observed"] = {
        "metrics": list(lowq_metrics),
        "left_basis": lowq_best["left_basis"],
        "right_basis": lowq_best["right_basis"],
      }
      relation["observed_e2_upper_bound"] = (
        lowq_metrics[0] - minimum_metrics[0]
      )
    relations.append(relation)
  return {
    "format": "cryptoqubo.modular-basis-pareto.v1",
    "metrics": ["total_variables", "maxQ", "nnz", "L1"],
    "warning": (
      "observed_e2_upper_bound is exact only when every smaller total-width "
      "layer has a complete infeasibility/feasibility census"
    ),
    "relations": relations,
  }


def render_text(payload: Mapping) -> str:
  rows = [
    "# Product-basis Pareto summary for canonical target k=1",
    "# metrics=(total_variables,maxQ,nnz,L1)",
    "# e2 is an observed upper bound unless all smaller widths are certified",
  ]
  for relation in payload["relations"]:
    minimum = tuple(relation["minimum_observed"]["metrics"])
    lowq = relation["maxQ2_minimum_observed"]
    lowq_text = "none" if lowq is None else str(tuple(lowq["metrics"]))
    rows.append(
      f"p={relation['modulus']} min={minimum} maxQ2={lowq_text} "
      f"e2<={relation['observed_e2_upper_bound']} "
      f"pareto={len(relation['pareto_metrics'])} "
      f"certificates={relation['certificate_count']}"
    )
  return "\n".join(rows) + "\n"


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("catalog", type=Path)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  args = parser.parse_args()
  records = [
    json.loads(line) for line in args.catalog.read_text(
      encoding="utf-8"
    ).splitlines() if line.strip()
  ]
  payload = summarize_records(records)
  _atomic_write(args.json, json.dumps(payload, indent=2) + "\n")
  _atomic_write(args.text, render_text(payload))
  print(render_text(payload), end="")


if __name__ == "__main__":
  main()
