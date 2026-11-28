#!/usr/bin/env python3
"""Audit catalog representative maps as codes on inverse-pair graphs."""

from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
import math
from pathlib import Path
import sys
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache


def bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((int(value) >> index) & 1 for index in range(width))


def primitive_roots(prime: int) -> tuple[int, ...]:
  order = prime - 1
  remaining = order
  prime_factors = set()
  divisor = 2
  while divisor * divisor <= remaining:
    if remaining % divisor == 0:
      prime_factors.add(divisor)
      while remaining % divisor == 0:
        remaining //= divisor
    divisor += 1
  if remaining > 1:
    prime_factors.add(remaining)
  return tuple(
    candidate for candidate in range(2, prime)
    if all(pow(candidate, order // factor, prime) != 1
           for factor in prime_factors)
  )


def subset_residue(word: int, basis: Sequence[int], modulus: int) -> int:
  return sum(
    int(weight) for index, weight in enumerate(basis)
    if (int(word) >> index) & 1
  ) % modulus


def ground_state_choices(modulus: int, entry: Sequence) -> dict[
    int, tuple[tuple[int, int], ...]
]:
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
  groups: dict[int, set[tuple[int, int]]] = {}
  for left_word, right_word, _auxiliary in entry[5]:
    left = subset_residue(left_word, left_basis, modulus)
    right = subset_residue(right_word, right_basis, modulus)
    if left * right % modulus != 1:
      raise ValueError(f"catalog zero row is invalid at p={modulus}")
    groups.setdefault(left, set()).add((int(left_word), int(right_word)))
  expected = set(range(1, modulus))
  if set(groups) != expected:
    raise ValueError(
      f"catalog leaf p={modulus} misses inverse fibers "
      f"{sorted(expected - set(groups))}"
    )
  return {
    residue: tuple(sorted(rows)) for residue, rows in sorted(groups.items())
  }


def representative_maps(
    choices: dict[int, tuple[tuple[int, int], ...]],
    maximum: int = 4096,
) -> tuple[dict[int, tuple[int, int]], ...]:
  count = math.prod(len(rows) for rows in choices.values())
  if count > maximum:
    # Preserve the existential semantics in the report, but avoid silently
    # turning a huge product into a search campaign.
    return ({residue: rows[0] for residue, rows in choices.items()},)
  residues = tuple(choices)
  return tuple(
    dict(zip(residues, selected))
    for selected in itertools.product(*(choices[r] for r in residues))
  )


def symmetry_audit(
    modulus: int,
    entry: Sequence,
    choices: dict[int, tuple[tuple[int, int], ...]],
    representative_map: dict[int, tuple[int, int]],
) -> dict:
  left_width, right_width = int(entry[0]), int(entry[1])
  left_mask, right_mask = (1 << left_width) - 1, (1 << right_width) - 1
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])

  def complement(residue: int, pair: tuple[int, int]):
    transformed = left_mask ^ pair[0], right_mask ^ pair[1]
    new_left = subset_residue(transformed[0], left_basis, modulus)
    new_right = subset_residue(transformed[1], right_basis, modulus)
    return new_left, new_right, transformed

  swap_closed = all(
    (right_word, left_word) in choices[pow(residue, -1, modulus)]
    for residue, rows in choices.items()
    for left_word, right_word in rows
  ) if left_width == right_width else False
  swap_map_matches = sum(
    representative_map[pow(residue, -1, modulus)]
    == (right_word, left_word)
    for residue, (left_word, right_word) in representative_map.items()
  ) if left_width == right_width else 0

  complement_closed = True
  complement_map_matches = 0
  complement_targets = {}
  for residue, rows in choices.items():
    for pair in rows:
      new_left, new_right, transformed = complement(residue, pair)
      complement_targets.setdefault(residue, new_left)
      if (
          new_left * new_right % modulus != 1
          or transformed not in choices.get(new_left, ())
      ):
        complement_closed = False
    pair = representative_map[residue]
    new_left, new_right, transformed = complement(residue, pair)
    if (
        new_left * new_right % modulus == 1
        and representative_map.get(new_left) == transformed
    ):
      complement_map_matches += 1
  return {
    "ground_relation_swap_closed": swap_closed,
    "selected_map_swap_matches": swap_map_matches,
    "selected_map_swap_fraction": swap_map_matches / (modulus - 1),
    "ground_relation_complement_closed": complement_closed,
    "selected_map_complement_matches": complement_map_matches,
    "selected_map_complement_fraction": (
      complement_map_matches / (modulus - 1)
    ),
    "complement_semantic_map_is_negation": all(
      target == (-residue) % modulus
      for residue, target in complement_targets.items()
    ),
  }


def berlekamp_massey(sequence: Sequence[int]) -> int:
  """Return binary linear complexity of a finite sequence."""
  sequence = tuple(int(value) & 1 for value in sequence)
  connection = [1] + [0] * len(sequence)
  previous = [1] + [0] * len(sequence)
  complexity = 0
  offset = -1
  for index in range(len(sequence)):
    discrepancy = sequence[index]
    for distance in range(1, complexity + 1):
      discrepancy ^= connection[distance] & sequence[index - distance]
    if not discrepancy:
      continue
    old = connection[:]
    shift = index - offset
    for position in range(len(sequence) - shift):
      connection[position + shift] ^= previous[position]
    if 2 * complexity <= index:
      complexity = index + 1 - complexity
      offset = index
      previous = old
  return complexity


def least_cyclic_period(sequence: Sequence[int]) -> int:
  sequence = tuple(sequence)
  for period in range(1, len(sequence) + 1):
    if len(sequence) % period == 0 and all(
        sequence[index] == sequence[index % period]
        for index in range(len(sequence))
    ):
      return period
  return len(sequence)


def periodic_autocorrelations(sequence: Sequence[int]) -> tuple[int, ...]:
  signs = tuple(1 if int(value) == 0 else -1 for value in sequence)
  return tuple(
    sum(signs[index] * signs[(index + shift) % len(signs)]
        for index in range(len(signs)))
    for shift in range(1, len(signs))
  )


def affine_cyclic_transform(
    first: Sequence[int], second: Sequence[int]
) -> tuple[int, int, int] | None:
  """Return a shift/decimation/complement map on a cyclic index set."""
  first, second = tuple(first), tuple(second)
  if len(first) != len(second):
    return None
  order = len(first)
  for multiplier in range(1, order):
    if math.gcd(multiplier, order) != 1:
      continue
    for offset in range(order):
      transformed = tuple(
        first[(multiplier * index + offset) % order]
        for index in range(order)
      )
      if transformed == second:
        return multiplier, offset, 0
      if tuple(1 ^ bit for bit in transformed) == second:
        return multiplier, offset, 1
  return None


def affine_cyclic_equivalent(
    first: Sequence[int], second: Sequence[int]
) -> bool:
  return affine_cyclic_transform(first, second) is not None


def affine_cyclic_classes(
    sequences: Sequence[Sequence[int]],
) -> tuple[tuple[int, ...], ...]:
  remaining = set(range(len(sequences)))
  classes = []
  while remaining:
    representative = min(remaining)
    equivalent = tuple(sorted(
      index for index in remaining
      if affine_cyclic_equivalent(sequences[representative], sequences[index])
    ))
    classes.append(equivalent)
    remaining.difference_update(equivalent)
  return tuple(classes)


def monomials(variable_count: int, degree: int) -> tuple[tuple[int, ...], ...]:
  return tuple(
    term for size in range(degree + 1)
    for term in itertools.combinations(range(variable_count), size)
  )


def gf2_consistent(
    rows: Sequence[Sequence[int]],
    values: Sequence[int],
    degree: int,
) -> tuple[bool, int, int]:
  """Test polynomial interpolation and return rank/column count."""
  if not rows:
    return True, 0, 0
  terms = monomials(len(rows[0]), degree)
  columns = len(terms)
  equations = []
  for row, value in zip(rows, values):
    mask = 0
    for column, term in enumerate(terms):
      if all(row[index] for index in term):
        mask |= 1 << column
    equations.append(mask | ((int(value) & 1) << columns))
  pivots = {}
  for equation in equations:
    coefficients = equation & ((1 << columns) - 1)
    while coefficients:
      pivot = coefficients.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = equation
        break
      equation ^= pivots[pivot]
      coefficients = equation & ((1 << columns) - 1)
    else:
      if (equation >> columns) & 1:
        return False, len(pivots), columns
  return True, len(pivots), columns


def gf2_holdout(
    train_rows: Sequence[Sequence[int]],
    train_values: Sequence[int],
    test_rows: Sequence[Sequence[int]],
    test_values: Sequence[int],
    degree: int,
) -> dict:
  """Report which holdout labels are forced by the training equations."""
  if not train_rows:
    variable_count = len(test_rows[0]) if test_rows else 0
    return {
      "training_consistent": True,
      "training_rank": 0,
      "columns": len(monomials(variable_count, degree)),
      "forced_correct": 0,
      "forced_incorrect": 0,
      "undetermined": len(test_rows),
    }
  terms = monomials(len(train_rows[0]), degree)
  columns = len(terms)

  def encoded(row: Sequence[int], value: int = 0) -> int:
    mask = 0
    for column, term in enumerate(terms):
      if all(row[index] for index in term):
        mask |= 1 << column
    return mask | ((int(value) & 1) << columns)

  pivots = {}
  consistent = True
  for row, value in zip(train_rows, train_values):
    equation = encoded(row, value)
    coefficients = equation & ((1 << columns) - 1)
    while coefficients:
      pivot = coefficients.bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = equation
        break
      equation ^= pivots[pivot]
      coefficients = equation & ((1 << columns) - 1)
    else:
      if (equation >> columns) & 1:
        consistent = False
        break
  if not consistent:
    return {
      "training_consistent": False,
      "training_rank": len(pivots),
      "columns": columns,
      "forced_correct": 0,
      "forced_incorrect": 0,
      "undetermined": len(test_rows),
    }
  forced_correct = forced_incorrect = undetermined = 0
  for row, expected in zip(test_rows, test_values):
    equation = encoded(row)
    coefficients = equation & ((1 << columns) - 1)
    while coefficients:
      pivot = coefficients.bit_length() - 1
      if pivot not in pivots:
        undetermined += 1
        break
      equation ^= pivots[pivot]
      coefficients = equation & ((1 << columns) - 1)
    else:
      predicted = (equation >> columns) & 1
      if predicted == (int(expected) & 1):
        forced_correct += 1
      else:
        forced_incorrect += 1
  return {
    "training_consistent": True,
    "training_rank": len(pivots),
    "columns": columns,
    "forced_correct": forced_correct,
    "forced_incorrect": forced_incorrect,
    "undetermined": undetermined,
  }


def minimum_polynomial_degree(
    rows: Sequence[Sequence[int]], values: Sequence[int], maximum: int = 3
) -> int | None:
  for degree in range(maximum + 1):
    if gf2_consistent(rows, values, degree)[0]:
      return degree
  return None


def exponent_rows(
    modulus: int,
    root: int,
    representative_map: dict[int, tuple[int, int]],
    left_width: int,
    right_width: int,
) -> tuple[tuple[int, int, int, int, tuple[int, ...]], ...]:
  order = modulus - 1
  result = []
  residue = 1
  for exponent in range(order):
    inverse_exponent = (-exponent) % order
    inverse = pow(residue, -1, modulus)
    left_word, right_word = representative_map[residue]
    result.append((
      exponent,
      inverse_exponent,
      residue,
      inverse,
      bits(left_word, left_width) + bits(right_word, right_width),
    ))
    residue = residue * root % modulus
  return tuple(result)


def code_metrics(
    modulus: int,
    root: int,
    representative_map: dict[int, tuple[int, int]],
    left_width: int,
    right_width: int,
    *,
    include_cyclic_design: bool = False,
) -> dict:
  rows = exponent_rows(
    modulus, root, representative_map, left_width, right_width
  )
  exponent_width = (modulus - 2).bit_length()
  inputs = tuple(
    bits(exponent, exponent_width) + bits(inverse_exponent, exponent_width)
    for exponent, inverse_exponent, _residue, _inverse, _output in rows
  )
  outputs = tuple(row[-1] for row in rows)
  coordinate_sequences = tuple(zip(*outputs))
  degrees = tuple(
    minimum_polynomial_degree(inputs, sequence, maximum=3)
    for sequence in coordinate_sequences
  )
  complexities = tuple(
    berlekamp_massey(sequence) for sequence in coordinate_sequences
  )
  periods = tuple(
    least_cyclic_period(sequence) for sequence in coordinate_sequences
  )
  result = {
    "root": root,
    "joint_log_anf_degrees": degrees,
    "maximum_joint_log_anf_degree": max(
      (degree if degree is not None else 99 for degree in degrees), default=0
    ),
    "total_joint_log_anf_degree": sum(
      degree if degree is not None else 99 for degree in degrees
    ),
    "linear_complexities": complexities,
    "maximum_linear_complexity": max(complexities, default=0),
    "total_linear_complexity": sum(complexities),
    "cyclic_periods": periods,
    "proper_period_coordinates": sum(
      period < modulus - 1 for period in periods
    ),
  }
  if include_cyclic_design:
    autocorrelations = tuple(
      periodic_autocorrelations(sequence) for sequence in coordinate_sequences
    )
    forced_half_shift = (modulus - 1) // 2
    nonforced_autocorrelations = tuple(
      tuple(
        value for shift, value in enumerate(values, 1)
        if shift != forced_half_shift
      )
      for values in autocorrelations
    )
    cyclic_classes = affine_cyclic_classes(coordinate_sequences)
    class_transforms = tuple(
      tuple({
        "coordinate": index,
        "multiplier": transform[0],
        "offset": transform[1],
        "complement": transform[2],
      } for index in indices for transform in (
        affine_cyclic_transform(
          coordinate_sequences[indices[0]], coordinate_sequences[index]
        ),
      ) if transform is not None)
      for indices in cyclic_classes
    )
    half_order = (modulus - 1) // 2
    shift_ladders = []
    for indices, transforms in zip(cyclic_classes, class_transforms):
      representative = coordinate_sequences[indices[0]]
      antipodal = all(
        representative[(index + half_order) % (modulus - 1)]
        == 1 ^ representative[index]
        for index in range(modulus - 1)
      )
      normalized = [
        {
          **transform,
          "effective_offset": (
            transform["offset"]
            + (half_order if antipodal and transform["complement"] else 0)
          ) % (modulus - 1),
        }
        for transform in transforms
      ]
      left = sorted(
        (item for item in normalized
         if item["coordinate"] < left_width and item["multiplier"] == 1),
        key=lambda item: item["coordinate"],
      )
      if len(left) < 2:
        continue
      offsets = tuple(item["effective_offset"] for item in left)
      step = (offsets[1] - offsets[0]) % (modulus - 1)
      arithmetic = all(
        (offsets[index] - offsets[index - 1]) % (modulus - 1) == step
        for index in range(2, len(offsets))
      )
      right = sorted(
        (item for item in normalized
         if item["coordinate"] >= left_width
         and item["multiplier"] == modulus - 2),
        key=lambda item: item["coordinate"],
      )
      shift_ladders.append({
        "class": indices,
        "mother_antipodal": antipodal,
        "left_coordinates": tuple(item["coordinate"] for item in left),
        "left_effective_offsets": offsets,
        "arithmetic_progression": arithmetic,
        "step": step if arithmetic else None,
        "right_inversion_coordinates": tuple(
          item["coordinate"] for item in right
        ),
        "right_effective_offsets": tuple(
          item["effective_offset"] for item in right
        ),
        "right_offsets_are_left_offsets": all(
          item["effective_offset"] in offsets for item in right
        ),
      })
    result.update({
      "autocorrelation_distinct_levels_excluding_half_shift": tuple(
        len(set(values)) for values in nonforced_autocorrelations
      ),
      "autocorrelation_maximum_absolute_excluding_half_shift": tuple(
        max(map(abs, values), default=0)
        for values in nonforced_autocorrelations
      ),
      "affine_cyclic_equivalence_classes": cyclic_classes,
      "affine_cyclic_equivalence_class_count": len(cyclic_classes),
      "affine_cyclic_equivalence_class_sizes": tuple(
        len(indices) for indices in cyclic_classes
      ),
      "affine_cyclic_class_transforms": class_transforms,
      "cyclic_shift_ladders": shift_ladders,
    })
  return result


def fixed_width_features(
    name: str,
    modulus: int,
    exponent: int,
    inverse_exponent: int,
    residue: int,
    inverse: int,
    weight: int,
    coordinate: int,
    side: int,
    width: int = 6,
) -> tuple[int, ...]:
  families = {
    "log-pair-position": (
      bits(exponent, width) + bits(inverse_exponent, width)
      + bits(coordinate, 3) + (side,)
    ),
    "residue-pair-weight": (
      bits(residue, width) + bits(inverse, width)
      + bits(weight, width) + (side,)
    ),
    "joint-no-modulus": (
      bits(exponent, width) + bits(inverse_exponent, width)
      + bits(residue, width) + bits(inverse, width)
      + bits(weight, width) + bits(coordinate, 3) + (side,)
    ),
    "joint-with-modulus": (
      bits(exponent, width) + bits(inverse_exponent, width)
      + bits(residue, width) + bits(inverse, width)
      + bits(weight, width) + bits(coordinate, 3) + (side,)
      + bits(modulus, width)
    ),
  }
  return families[name]


def pooled_rule_audit(leaves: Sequence[dict]) -> tuple[dict, ...]:
  records = []
  feature_width = max((leaf["modulus"] - 1).bit_length() for leaf in leaves)
  for family in (
      "log-pair-position",
      "residue-pair-weight",
      "joint-no-modulus",
      "joint-with-modulus",
  ):
    rows = []
    values = []
    sample_primes = []
    per_prime_counts = Counter()
    for leaf in leaves:
      modulus = leaf["modulus"]
      left_basis, right_basis = leaf["left_basis"], leaf["right_basis"]
      for exponent, inverse_exponent, residue, inverse, output in leaf["rows"]:
        for side, basis in enumerate((left_basis, right_basis)):
          offset = 0 if side == 0 else len(left_basis)
          for coordinate, weight in enumerate(basis):
            rows.append(fixed_width_features(
              family, modulus, exponent, inverse_exponent, residue, inverse,
              weight, coordinate, side, width=feature_width,
            ))
            values.append(output[offset + coordinate])
            sample_primes.append(modulus)
            per_prime_counts[modulus] += 1
    degree_records = []
    for degree in (1, 2):
      feasible, rank, columns = gf2_consistent(rows, values, degree)
      training_indices = [
        index for index, prime in enumerate(sample_primes) if prime <= 41
      ]
      holdout_indices = [
        index for index, prime in enumerate(sample_primes) if prime >= 43
      ]
      degree_records.append({
        "degree": degree,
        "exact": feasible,
        "rank": rank,
        "columns": columns,
        "samples": len(rows),
        "train_29_41_holdout_43_47": gf2_holdout(
          [rows[index] for index in training_indices],
          [values[index] for index in training_indices],
          [rows[index] for index in holdout_indices],
          [values[index] for index in holdout_indices],
          degree,
        ),
      })
    records.append({
      "family": family,
      "per_prime_samples": dict(sorted(per_prime_counts.items())),
      "degrees": degree_records,
    })
  return tuple(records)


def aligned_coordinate_audit(leaves: Sequence[dict]) -> dict:
  feature_width = max((leaf["modulus"] - 1).bit_length() for leaf in leaves)
  exact_counts = {"lsb-index": Counter(), "msb-offset": Counter()}
  totals = Counter()
  holdout_counts = {
    alignment: {degree: Counter() for degree in (1, 2)}
    for alignment in exact_counts
  }
  for alignment in exact_counts:
    keys = set()
    for leaf in leaves:
      for side, basis in enumerate((leaf["left_basis"], leaf["right_basis"])):
        keys.update((side, index) for index in range(len(basis)))
    for side, position in sorted(keys):
      rows = []
      values = []
      sample_primes = []
      contributing = set()
      for leaf in leaves:
        basis = leaf["left_basis"] if side == 0 else leaf["right_basis"]
        coordinate = position if alignment == "lsb-index" else len(basis) - 1 - position
        if not 0 <= coordinate < len(basis):
          continue
        offset = 0 if side == 0 else len(leaf["left_basis"])
        for exponent, inverse_exponent, residue, inverse, output in leaf["rows"]:
          rows.append(
            bits(exponent, feature_width)
            + bits(inverse_exponent, feature_width)
            + bits(residue, feature_width) + bits(inverse, feature_width)
          )
          values.append(output[offset + coordinate])
          sample_primes.append(leaf["modulus"])
          contributing.add(leaf["modulus"])
      if len(contributing) < 2:
        continue
      totals[alignment] += 1
      for degree in (1, 2):
        if gf2_consistent(rows, values, degree)[0]:
          exact_counts[alignment][degree] += 1
        training_indices = [
          index for index, prime in enumerate(sample_primes) if prime <= 41
        ]
        holdout_indices = [
          index for index, prime in enumerate(sample_primes) if prime >= 43
        ]
        audit = gf2_holdout(
          [rows[index] for index in training_indices],
          [values[index] for index in training_indices],
          [rows[index] for index in holdout_indices],
          [values[index] for index in holdout_indices],
          degree,
        )
        holdout_counts[alignment][degree].update({
          key: int(audit[key]) for key in (
            "forced_correct", "forced_incorrect", "undetermined"
          )
        })
  return {
    alignment: {
      "coordinate_families": totals[alignment],
      "exact_affine": exact_counts[alignment][1],
      "exact_quadratic_including_affine": (
        exact_counts[alignment][2]
      ),
      "train_29_41_holdout_43_47": {
        str(degree): dict(holdout_counts[alignment][degree])
        for degree in (1, 2)
      },
    }
    for alignment in exact_counts
  }


def analyze(cache_path: Path, primes: Sequence[int]) -> dict:
  cache = load_modular_cache(cache_path)
  leaf_records = []
  pooled_leaves = []
  for modulus in primes:
    entry = cache.get((modulus, 1, False))
    if entry is None or entry[7]:
      raise ValueError(f"missing zero-auxiliary target-one leaf p={modulus}")
    choices = ground_state_choices(modulus, entry)
    maps = representative_maps(choices)
    roots = primitive_roots(modulus)
    canonical_root = roots[0]
    candidates = []
    for map_index, representative_map in enumerate(maps):
      map_symmetry = symmetry_audit(
        modulus, entry, choices, representative_map
      )
      antipodal_misses = (
        modulus - 1 - map_symmetry["selected_map_complement_matches"]
        if map_symmetry["ground_relation_complement_closed"]
        and map_symmetry["complement_semantic_map_is_negation"] else 0
      )
      for root in roots:
        metrics = code_metrics(
          modulus, root, representative_map, int(entry[0]), int(entry[1])
        )
        candidates.append((
          (
            antipodal_misses,
            metrics["maximum_joint_log_anf_degree"],
            metrics["total_joint_log_anf_degree"],
            metrics["maximum_linear_complexity"],
            metrics["total_linear_complexity"],
            root,
            map_index,
          ),
          map_index,
          representative_map,
          metrics,
        ))
    _score, map_index, best_map, best_metrics = min(candidates)
    canonical_metrics = code_metrics(
      modulus, canonical_root, best_map, int(entry[0]), int(entry[1]),
      include_cyclic_design=True,
    )
    canonical_rows = exponent_rows(
      modulus, canonical_root, best_map, int(entry[0]), int(entry[1])
    )
    pooled_leaves.append({
      "modulus": modulus,
      "left_basis": tuple(entry[2]),
      "right_basis": tuple(entry[3]),
      "rows": canonical_rows,
    })
    multiplicities = Counter(map(len, choices.values()))
    leaf_records.append({
      "modulus": modulus,
      "widths": [int(entry[0]), int(entry[1])],
      "left_basis": list(entry[2]),
      "right_basis": list(entry[3]),
      "zero_rows": len(entry[5]),
      "fiber_choice_multiplicities": dict(sorted(multiplicities.items())),
      "representative_maps_examined": len(maps),
      "canonical_primitive_root": canonical_root,
      "selected_map_index": map_index,
      "inverse_pair_symmetries": symmetry_audit(
        modulus, entry, choices, best_map
      ),
      "canonical_root_metrics": canonical_metrics,
      "best_root_metrics": best_metrics,
    })
  pooled = pooled_rule_audit(pooled_leaves)
  aligned = aligned_coordinate_audit(pooled_leaves)
  exact_pooled = [
    (record["family"], item["degree"])
    for record in pooled for item in record["degrees"] if item["exact"]
  ]
  return {
    "format": "cryptoqubo.inverse-pair-codebook-audit.v1",
    "cache": str(cache_path),
    "primes": list(primes),
    "scope": (
      "complete zero-auxiliary target-one catalog leaves; one ground-state "
      "representative per inverse fiber"
    ),
    "leaves": leaf_records,
    "pooled_coordinate_rule_audit": pooled,
    "aligned_coordinate_rule_audit": aligned,
    "exact_pooled_degree_at_most_two_rules": exact_pooled,
    "conclusion": (
      "at least one tested shared affine/quadratic coordinate rule survives"
      if exact_pooled else
      "no tested shared affine/quadratic coordinate rule describes the six leaves"
    ),
  }


def parse_primes(text: str) -> tuple[int, ...]:
  return tuple(int(value) for value in text.split(",") if value)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--primes", type=parse_primes, default=(29, 31, 37, 41, 43, 47))
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  payload = analyze(args.cache, args.primes)
  rendered = json.dumps(payload, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
