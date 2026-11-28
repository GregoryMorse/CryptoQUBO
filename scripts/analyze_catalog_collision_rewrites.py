#!/usr/bin/env python3
"""Analyze catalog radix codebooks as oriented subset-sum rewrite systems.

Two bit words encode the same residue whenever their XOR support admits two
equal-weight partitions.  For each such collision mask this script records
which endpoint the catalog chose, viewed as a Boolean function of the bits
outside the mask.  It tests whether that orientation is a signed-affine
threshold and reports an ANF whenever the complete context cube is observed.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_array

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def bits(word: int, width: int) -> tuple[int, ...]:
  return tuple((word >> index) & 1 for index in range(width))


def anf(table: dict[tuple[int, ...], int]) -> tuple[int, ...] | None:
  width = len(next(iter(table), ()))
  cube = {bits(mask, width) for mask in range(1 << width)}
  if set(table) != cube:
    return None
  values = [table[bits(mask, width)] for mask in range(1 << width)]
  for variable in range(width):
    for mask in range(1 << width):
      if mask & (1 << variable):
        values[mask] ^= values[mask ^ (1 << variable)]
  return tuple(mask for mask, value in enumerate(values) if value)


def threshold_fit(table: dict[tuple[int, ...], int]) -> dict:
  width = len(next(iter(table), ()))
  # Variables are context weights, bias, and their common absolute bound.
  objective = np.zeros(width + 2)
  objective[-1] = 1.0
  inequalities = []
  bounds = []
  for point, label in table.items():
    signed = 1.0 if label else -1.0
    row = np.zeros(width + 2)
    row[:width] = -signed * np.asarray(point, dtype=float)
    row[width] = -signed
    inequalities.append(row)
    bounds.append(-1.0)
  for index in range(width + 1):
    upper = np.zeros(width + 2)
    upper[index] = 1.0
    upper[-1] = -1.0
    inequalities.append(upper)
    bounds.append(0.0)
    lower = np.zeros(width + 2)
    lower[index] = -1.0
    lower[-1] = -1.0
    inequalities.append(lower)
    bounds.append(0.0)
  result = linprog(
    objective,
    A_ub=np.asarray(inequalities),
    b_ub=np.asarray(bounds),
    bounds=[(None, None)] * (width + 1) + [(0.0, None)],
    method="highs",
  )
  payload = {"feasible": bool(result.success)}
  if result.success:
    payload.update({
      "minimum_max_abs": float(result.x[-1]),
      "weights": result.x[:width].tolist(),
      "bias": float(result.x[width]),
    })
  return payload


def side_report(
    modulus: int,
    basis: tuple[int, ...],
    selected: dict[int, tuple[int, ...]],
    opposite_by_residue: dict[int, tuple[int, ...]],
) -> dict:
  width = len(basis)
  grouped = defaultdict(list)
  for word_value in range(1 << width):
    word = bits(word_value, width)
    value = sum(bit * weight for bit, weight in zip(word, basis)) % modulus
    grouped[value].append(word)

  occurrences = defaultdict(list)
  for value, words in grouped.items():
    for first, second in combinations(words, 2):
      mask = tuple(a ^ b for a, b in zip(first, second))
      occurrences[mask].append((value, first, second))

  records = []
  for mask, pairs in occurrences.items():
    pivot = next(index for index, bit in enumerate(mask) if bit)
    outside = tuple(index for index, bit in enumerate(mask) if not bit)
    table = {}
    opposite_table = {}
    missing = []
    for value, first, second in pairs:
      choice = selected.get(value)
      context = tuple(first[index] for index in outside)
      if choice == first:
        table[context] = first[pivot]
        opposite_table[opposite_by_residue[value]] = first[pivot]
      elif choice == second:
        table[context] = second[pivot]
        opposite_table[opposite_by_residue[value]] = second[pivot]
      else:
        missing.append(value)
    coefficients = anf(table)
    records.append({
      "mask": list(mask),
      "support": [index for index, bit in enumerate(mask) if bit],
      "support_weights": [weight for weight, bit in zip(basis, mask) if bit],
      "occurrences": len(pairs),
      "context_coordinates": list(outside),
      "context_cube_size": 1 << len(outside),
      "selected_endpoint_observations": len(table),
      "missing_selected_endpoint_residues": sorted(missing),
      "threshold": threshold_fit(table) if table else {"feasible": None},
      "opposite_operand_threshold": (
        threshold_fit(opposite_table)
        if opposite_table else {"feasible": None}
      ),
      "anf_masks": None if coefficients is None else list(coefficients),
      "anf_degree": (
        None if coefficients is None
        else max((mask.bit_count() for mask in coefficients), default=0)
      ),
    })
  records.sort(key=lambda item: (-item["occurrences"], item["mask"]))
  observed = [record for record in records if record["selected_endpoint_observations"]]
  rule_for_mask = {}
  for record in observed:
    if record["threshold"]["feasible"]:
      rule_for_mask[tuple(record["mask"])] = (
        record["context_coordinates"], record["threshold"], "local"
      )
    elif record["opposite_operand_threshold"]["feasible"]:
      rule_for_mask[tuple(record["mask"])] = (
        tuple(range(len(next(iter(opposite_by_residue.values()))))),
        record["opposite_operand_threshold"], "opposite"
      )

  reconstructed = {}
  unresolved = []
  eliminated_by_mask = {mask: set() for mask in rule_for_mask}
  for value, words in grouped.items():
    if value not in selected:
      continue
    losses = {word: 0 for word in words}
    for first, second in combinations(words, 2):
      mask = tuple(a ^ b for a, b in zip(first, second))
      rule = rule_for_mask.get(mask)
      if rule is None:
        continue
      coordinates, fit, source = rule
      feature_word = (
        first if source == "local" else opposite_by_residue[value]
      )
      point = np.asarray(
        [feature_word[index] for index in coordinates], dtype=float
      )
      score = float(np.dot(fit["weights"], point) + fit["bias"])
      desired = int(score > 0)
      pivot = next(index for index, bit in enumerate(mask) if bit)
      if first[pivot] == desired and second[pivot] != desired:
        losses[second] += 1
        eliminated_by_mask[mask].add((value, second))
      elif second[pivot] == desired and first[pivot] != desired:
        losses[first] += 1
        eliminated_by_mask[mask].add((value, first))
    sinks = [word for word, loss in losses.items() if loss == 0]
    if len(sinks) == 1:
      reconstructed[value] = sinks[0]
    else:
      unresolved.append({"residue": value, "sink_count": len(sinks)})
  reconstruction_mismatches = [
    value for value, word in reconstructed.items() if selected[value] != word
  ]
  universe = {
    (value, word)
    for value, words in grouped.items() if value in selected
    for word in words if word != selected[value]
  }
  coverable = set().union(*eliminated_by_mask.values())
  minimum_rule_masks = None
  if universe and universe.issubset(coverable):
    masks = tuple(eliminated_by_mask)
    items = tuple(universe)
    item_index = {item: index for index, item in enumerate(items)}
    row_indices = []
    column_indices = []
    data = []
    for column, mask in enumerate(masks):
      for item in eliminated_by_mask[mask]:
        if item in item_index:
          row_indices.append(item_index[item])
          column_indices.append(column)
          data.append(-1.0)
    coverage = csr_array(
      (data, (row_indices, column_indices)),
      shape=(len(items), len(masks)),
    )
    cover = milp(
      np.ones(len(masks)),
      integrality=np.ones(len(masks)),
      bounds=Bounds(np.zeros(len(masks)), np.ones(len(masks))),
      constraints=LinearConstraint(
        coverage, -np.inf * np.ones(len(items)), -np.ones(len(items))
      ),
      options={"time_limit": 30.0},
    )
    if cover.success:
      minimum_rule_masks = [
        list(mask) for mask, value in zip(masks, cover.x) if value > 0.5
      ]
  return {
    "basis": list(basis),
    "width": width,
    "representation_multiplicities": dict(sorted(Counter(
      len(words) for words in grouped.values()
    ).items())),
    "collision_masks": len(records),
    "observed_collision_masks": len(observed),
    "all_observed_orientations_threshold": all(
      record["threshold"]["feasible"] for record in observed
    ),
    "all_observed_orientations_opposite_threshold": all(
      record["opposite_operand_threshold"]["feasible"]
      for record in observed
    ),
    "all_observed_orientations_either_threshold": all(
      record["threshold"]["feasible"]
      or record["opposite_operand_threshold"]["feasible"]
      for record in observed
    ),
    "complete_context_orientations": sum(
      record["selected_endpoint_observations"] == record["context_cube_size"]
      for record in records
    ),
    "threshold_rewrite_reconstruction": {
      "selected_residues": len(selected),
      "unique_sinks": len(reconstructed),
      "mismatch_residues": reconstruction_mismatches,
      "unresolved": unresolved,
      "catalog_reconstructed_exactly": (
        len(reconstructed) == len(selected) and not reconstruction_mismatches
      ),
      "noncanonical_words": len(universe),
      "words_eliminated_by_available_rules": len(universe & coverable),
      "exact_minimum_rule_count": (
        None if minimum_rule_masks is None else len(minimum_rule_masks)
      ),
      "exact_minimum_rule_masks": minimum_rule_masks,
    },
    "records": records,
  }


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument(
    "--witnesses", type=Path,
    help="analyze zero_witnesses from a remainder-state CEGAR checkpoint",
  )
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()

  entry = None
  source = str(args.cache)
  if args.witnesses:
    payload = json.loads(args.witnesses.read_text(encoding="utf-8"))
    if int(payload["modulus"]) != args.modulus:
      raise ValueError("witness modulus differs from the requested modulus")
    left_basis = tuple(map(int, payload["left_basis"]))
    right_basis = tuple(map(int, payload["right_basis"]))
    left_width, right_width = len(left_basis), len(right_basis)
    raw_witnesses = payload["zero_witnesses"]
    source = str(args.witnesses)
  else:
    entry = load_modular_cache(args.cache)[(args.modulus, args.target, False)]
    if entry[7]:
      raise ValueError("this audit requires a zero-auxiliary catalog leaf")
    left_width, right_width = map(int, entry[:2])
    left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
    raw_witnesses = None
  left_selected = {}
  right_selected = {}
  opposite_for_left = {}
  opposite_for_right = {}
  if raw_witnesses is not None:
    for witness in raw_witnesses:
      left_value, right_value = map(int, witness["semantic"])
      original = tuple(map(int, witness["original"]))
      left, right = original[:left_width], original[left_width:]
      left_selected[left_value] = left
      right_selected[right_value] = right
      opposite_for_left[left_value] = right
      opposite_for_right[right_value] = left
  else:
    for left_word, right_word, auxiliary_word in entry[5]:
      if auxiliary_word:
        continue
      left = bits(left_word, left_width)
      right = bits(right_word, right_width)
      left_value = sum(a * b for a, b in zip(left, left_basis)) % args.modulus
      right_value = sum(a * b for a, b in zip(right, right_basis)) % args.modulus
      left_selected[left_value] = left
      right_selected[right_value] = right
      opposite_for_left[left_value] = right
      opposite_for_right[right_value] = left
  result = {
    "format": "cryptoqubo.catalog-collision-rewrite-audit.v1",
    "modulus": args.modulus,
    "target": args.target,
    "source": source,
    "selected_rows": len(left_selected),
    "left": side_report(
      args.modulus, left_basis, left_selected, opposite_for_left
    ),
    "right": side_report(
      args.modulus, right_basis, right_selected, opposite_for_right
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
