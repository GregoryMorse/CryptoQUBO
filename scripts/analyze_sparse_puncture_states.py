#!/usr/bin/env python3
"""Find sparse Boolean-cube shears which simplify learned multiplier states."""

from __future__ import annotations

from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.multiplication_qubo import (
  _THREE_BY_FOUR_SEVEN_AUX_LABELS,
  _THREE_BY_THREE_FOUR_AUX_LABELS,
)
from scripts.analyze_multiplication_codebook_ensemble import (
  SERVER_CERTIFICATES,
  load_server_labels,
)


def coordinate_vectors(labels: tuple[int, ...], width: int) -> tuple[int, ...]:
  columns = [0] * width
  for row, label in enumerate(labels):
    for coordinate in range(width):
      columns[coordinate] |= ((label >> (width - 1 - coordinate)) & 1) << row
  return tuple(columns)


def anf_complexity(vector: int, variables: int) -> tuple[int, int, int]:
  values = [(vector >> row) & 1 for row in range(1 << variables)]
  for bit in range(variables):
    for subset in range(1 << variables):
      if subset & (1 << bit):
        values[subset] ^= values[subset ^ (1 << bit)]
  support = [subset for subset, coefficient in enumerate(values) if coefficient]
  return (
    max((subset.bit_count() for subset in support), default=0),
    len(support),
    vector.bit_count(),
  )


def cube_vector(pattern: tuple[int | None, ...]) -> int:
  vector = 0
  for row in range(1 << len(pattern)):
    if all(value is None or ((row >> bit) & 1) == value for bit, value in enumerate(pattern)):
      vector |= 1 << row
  return vector


def cube_name(pattern: tuple[int | None, ...], names: tuple[str, ...]) -> str:
  literals = []
  for value, name in zip(pattern, names):
    if value is not None:
      literals.append(name if value else f"~{name}")
  return " & ".join(literals) if literals else "1"


def ranked_cube_shears(
    columns: tuple[int, ...], names: tuple[str, ...], *, limit: int = 24
) -> list[dict[str, object]]:
  variables = len(names)
  baseline = tuple(anf_complexity(column, variables) for column in columns)
  candidates = []
  for raw_pattern in product((-1, 0, 1), repeat=variables):
    if all(value == -1 for value in raw_pattern):
      continue
    pattern = tuple(None if value == -1 else value for value in raw_pattern)
    event = cube_vector(pattern)
    corrected = tuple(anf_complexity(column ^ event, variables) for column in columns)
    improved = tuple(
      index for index, (before, after) in enumerate(zip(baseline, corrected))
      if after[:2] < before[:2]
    )
    if not improved:
      continue
    degree_reduction = sum(baseline[index][0] - corrected[index][0] for index in improved)
    term_reduction = sum(baseline[index][1] - corrected[index][1] for index in improved)
    candidates.append({
      "pattern": cube_name(pattern, names),
      "support": event.bit_count(),
      "coordinates_improved": list(improved),
      "degree_reduction": degree_reduction,
      "term_reduction": term_reduction,
      "corrected_complexities": [list(corrected[index]) for index in improved],
    })
  return sorted(
    candidates,
    key=lambda item: (
      -item["degree_reduction"],
      -item["term_reduction"],
      item["support"],
      item["pattern"],
    ),
  )[:limit]


def ranked_shared_cube_shears(
    codebooks: dict[str, tuple[int, ...]],
    names: tuple[str, ...],
    *,
    limit: int = 32,
) -> list[dict[str, object]]:
  variables = len(names)
  baselines = {
    name: tuple(anf_complexity(column, variables) for column in columns)
    for name, columns in codebooks.items()
  }
  candidates = []
  for raw_pattern in product((-1, 0, 1), repeat=variables):
    if all(value == -1 for value in raw_pattern):
      continue
    pattern = tuple(None if value == -1 else value for value in raw_pattern)
    event = cube_vector(pattern)
    per_codebook = {}
    for name, columns in codebooks.items():
      corrected = tuple(anf_complexity(column ^ event, variables) for column in columns)
      improved = tuple(
        index for index, (before, after) in enumerate(zip(baselines[name], corrected))
        if after[:2] < before[:2]
      )
      if improved:
        per_codebook[name] = {
          "coordinates": list(improved),
          "degree_reduction": sum(
            baselines[name][index][0] - corrected[index][0] for index in improved
          ),
          "term_reduction": sum(
            baselines[name][index][1] - corrected[index][1] for index in improved
          ),
        }
    if len(per_codebook) != len(codebooks):
      continue
    candidates.append({
      "pattern": cube_name(pattern, names),
      "support": event.bit_count(),
      "degree_reduction": sum(value["degree_reduction"] for value in per_codebook.values()),
      "term_reduction": sum(value["term_reduction"] for value in per_codebook.values()),
      "per_codebook": per_codebook,
    })
  return sorted(
    candidates,
    key=lambda item: (
      -item["degree_reduction"],
      -item["term_reduction"],
      item["support"],
      item["pattern"],
    ),
  )[:limit]


def ranked_cross_width_shears(
    q33: tuple[int, ...],
    q7_codebooks: dict[str, tuple[int, ...]],
    *,
    limit: int = 32,
) -> list[dict[str, object]]:
  names6 = ("b0", "b1", "b2", "a0", "a1", "a2")
  base33 = tuple(anf_complexity(column, 6) for column in q33)
  base7 = {
    name: tuple(anf_complexity(column, 7) for column in columns)
    for name, columns in q7_codebooks.items()
  }
  candidates = []
  for raw_pattern in product((-1, 0, 1), repeat=6):
    if all(value == -1 for value in raw_pattern):
      continue
    pattern = tuple(None if value == -1 else value for value in raw_pattern)
    event6 = cube_vector(pattern)
    for lift in ("cylinder", "low-face"):
      event7 = 0
      for first in range(8):
        for second in range(16):
          low_row = 8 * first + (second & 7)
          if ((event6 >> low_row) & 1) and (lift == "cylinder" or second < 8):
            event7 |= 1 << (16 * first + second)
      after33 = tuple(anf_complexity(column ^ event6, 6) for column in q33)
      improved33 = tuple(
        index for index, (before, after) in enumerate(zip(base33, after33))
        if after[:2] < before[:2]
      )
      if not improved33:
        continue
      per_q7 = {}
      for name, columns in q7_codebooks.items():
        corrected = tuple(anf_complexity(column ^ event7, 7) for column in columns)
        improved = tuple(
          index for index, (before, after) in enumerate(zip(base7[name], corrected))
          if after[:2] < before[:2]
        )
        if improved:
          per_q7[name] = {
            "coordinates": list(improved),
            "degree_reduction": sum(
              base7[name][index][0] - corrected[index][0] for index in improved
            ),
            "term_reduction": sum(
              base7[name][index][1] - corrected[index][1] for index in improved
            ),
          }
      if len(per_q7) != len(q7_codebooks):
        continue
      degree_reduction = sum(
        base33[index][0] - after33[index][0] for index in improved33
      ) + sum(value["degree_reduction"] for value in per_q7.values())
      term_reduction = sum(
        base33[index][1] - after33[index][1] for index in improved33
      ) + sum(value["term_reduction"] for value in per_q7.values())
      candidates.append({
        "pattern": cube_name(pattern, names6),
        "lift": lift,
        "support_3x3": event6.bit_count(),
        "coordinates_3x3": list(improved33),
        "degree_reduction": degree_reduction,
        "term_reduction": term_reduction,
        "per_q7": per_q7,
      })
  return sorted(
    candidates,
    key=lambda item: (
      -item["degree_reduction"],
      -item["term_reduction"],
      item["support_3x3"],
      item["pattern"],
      item["lift"],
    ),
  )[:limit]


def main() -> None:
  codebooks = {
    "3x3_q4": (tuple(_THREE_BY_THREE_FOUR_AUX_LABELS), 4),
    "3x4_q7_checked": (tuple(_THREE_BY_FOUR_SEVEN_AUX_LABELS), 7),
  }
  for path in SERVER_CERTIFICATES:
    if path.exists():
      codebooks[path.stem] = (load_server_labels(path), 7)

  payload = {
    "format": "cryptoqubo.sparse-puncture-state-audit.v1",
    "interpretation": (
      "a candidate event is XORed selectively into every coordinate it "
      "strictly simplifies in (ANF degree, ANF term count) order"
    ),
    "codebooks": {},
  }
  for name, (labels, width) in codebooks.items():
    variables = 6 if len(labels) == 64 else 7
    names = (
      ("b0", "b1", "b2", "a0", "a1", "a2")
      if variables == 6 else
      ("b0", "b1", "b2", "b3", "a0", "a1", "a2")
    )
    columns = coordinate_vectors(labels, width)
    payload["codebooks"][name] = {
      "baseline_complexities": [
        list(anf_complexity(column, variables)) for column in columns
      ],
      "best_cube_shears": ranked_cube_shears(columns, names),
    }
  unique_q7 = {
    name: coordinate_vectors(labels, width)
    for name, (labels, width) in codebooks.items()
    if width == 7 and name != "mul3x4_seven_drop5_server"
  }
  payload["shared_q7_cube_shears"] = ranked_shared_cube_shears(
    unique_q7,
    ("b0", "b1", "b2", "b3", "a0", "a1", "a2"),
  )
  q33_columns = coordinate_vectors(tuple(_THREE_BY_THREE_FOUR_AUX_LABELS), 4)
  payload["cross_width_cube_shears"] = ranked_cross_width_shears(
    q33_columns,
    unique_q7,
  )
  print(json.dumps(payload, indent=2))


if __name__ == "__main__":
  main()
