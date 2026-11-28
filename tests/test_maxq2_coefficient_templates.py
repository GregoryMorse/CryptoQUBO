from __future__ import annotations

import copy
import json
from pathlib import Path

from scripts.analyze_maxq2_coefficient_templates import (
  coefficient_graph,
  exactly_isomorphic,
  motif_counts,
  split_coefficients,
)


ROOT = Path(__file__).resolve().parents[1]
CATALOG = ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k_maxQ2.json"


def _entry(modulus: int) -> dict:
  payload = json.loads(CATALOG.read_text(encoding="utf-8"))
  return next(row for row in payload["entries"] if row["modulus"] == modulus)


def _permute_entry(entry: dict, permutation: tuple[int, ...]) -> dict:
  result = copy.deepcopy(entry)
  left_width = len(entry["left_basis"])
  right_width = len(entry["right_basis"])
  variable_count = left_width + right_width
  linear, pairs, constant = split_coefficients(
    entry["coefficients"], variable_count
  )
  combined_basis = list(entry["left_basis"]) + list(entry["right_basis"])
  result["left_basis"] = [combined_basis[i] for i in permutation[:left_width]]
  result["right_basis"] = [combined_basis[i] for i in permutation[left_width:]]
  coefficients = [linear[i] for i in permutation]
  coefficients.extend(
    pairs[tuple(sorted((permutation[first], permutation[second])))]
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )
  coefficients.append(constant)
  result["coefficients"] = coefficients
  return result


def test_exact_graph_allows_coordinate_permutation_and_side_swap():
  entry = _entry(13)
  # Reverse coordinates within both sides.
  permuted = _permute_entry(entry, (3, 2, 1, 0, 7, 6, 5, 4))
  assert exactly_isomorphic(coefficient_graph(entry), coefficient_graph(permuted))

  # Exchange the two complete sides.
  swapped = _permute_entry(entry, (4, 5, 6, 7, 0, 1, 2, 3))
  assert exactly_isomorphic(coefficient_graph(entry), coefficient_graph(swapped))


def test_exact_graph_rejects_coefficient_change():
  entry = _entry(17)
  changed = copy.deepcopy(entry)
  index = next(i for i, value in enumerate(changed["coefficients"][:-1]) if value)
  changed["coefficients"][index] = 2 if changed["coefficients"][index] != 2 else 1
  assert not exactly_isomorphic(coefficient_graph(entry), coefficient_graph(changed))


def test_motif_census_is_nonempty_and_deterministic():
  entry = _entry(19)
  assert motif_counts(entry) == motif_counts(entry)
  assert sum(motif_counts(entry).values()) == 45 + 120 + 210
