#!/usr/bin/env python3
"""Test the one-copy max-Q2 lift of the compact affine 512 leaf."""

from __future__ import annotations

import itertools
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import direct_power_of_two_affine_unit_product_qubo


def terms(coefficients, n):
  linear = list(map(int, coefficients[:n]))
  pairs = {}
  cursor = n
  for first in range(n):
    for second in range(first + 1, n):
      pairs[first, second] = int(coefficients[cursor])
      cursor += 1
  return linear, pairs, int(coefficients[cursor])


def gauge(linear, pairs, constant, mask):
  n = len(linear)
  fixed = [(mask >> index) & 1 for index in range(n)]
  signs = [1 - 2 * bit for bit in fixed]
  transformed_constant = constant + sum(
    linear[index] * fixed[index] for index in range(n)
  ) + sum(
    value * fixed[first] * fixed[second]
    for (first, second), value in pairs.items()
  )
  transformed_linear = [
    signs[index] * (
      linear[index] + sum(
        pairs[min(index, other), max(index, other)] * fixed[other]
        for other in range(n) if other != index
      )
    )
    for index in range(n)
  ]
  transformed_pairs = {
    pair: value * signs[pair[0]] * signs[pair[1]]
    for pair, value in pairs.items()
  }
  return transformed_linear, transformed_pairs, transformed_constant


def energies(linear, pairs, constant):
  n = len(linear)
  words = np.arange(1 << n, dtype=np.uint32)
  result = np.full(len(words), constant, dtype=np.int16)
  bits = [((words >> index) & 1).astype(np.int16) for index in range(n)]
  for index, value in enumerate(linear):
    if value:
      result += value * bits[index]
  for (first, second), value in pairs.items():
    if value:
      result += value * bits[first] * bits[second]
  return words, result


def main():
  problem, encoding = direct_power_of_two_affine_unit_product_qubo(9)
  n = problem.n
  linear, pairs, constant = terms(encoding.coefficients, n)
  mask = 4366
  linear, pairs, constant = gauge(linear, pairs, constant, mask)
  offenders = [pair for pair, value in pairs.items() if abs(value) > 2]
  print("gauge", mask, "linear_max", max(map(abs, linear)),
        "pair_offenders", [(pair, pairs[pair]) for pair in offenders])
  for duplicate in sorted(set(itertools.chain.from_iterable(offenders))):
    other = next(
      first if second == duplicate else second
      for first, second in offenders if duplicate in (first, second)
    )
    original = pairs[min(other, duplicate), max(other, duplicate)]
    for kept in range(-2, 3):
      routed = original - kept
      if abs(routed) > 2:
        continue
      candidate_linear = [*linear, 1]
      candidate_linear[duplicate] += 1
      candidate_pairs = dict(pairs)
      candidate_pairs[min(other, duplicate), max(other, duplicate)] = kept
      candidate_pairs[min(other, n), max(other, n)] = routed
      candidate_pairs[min(duplicate, n), max(duplicate, n)] = -2
      if max(map(abs, candidate_linear)) > 2 or max(
          map(abs, candidate_pairs.values()), default=0
      ) > 2:
        continue
      words, energy = energies(
        candidate_linear, candidate_pairs, constant,
      )
      mismatch = ((words >> duplicate) & 1) != ((words >> n) & 1)
      zeros = energy == 0
      report = {
        "duplicate": duplicate,
        "kept": kept,
        "routed": routed,
        "minimum": int(energy.min()),
        "zeros": int(zeros.sum()),
        "mismatch_minimum": int(energy[mismatch].min()),
        "mismatch_zeros": int((zeros & mismatch).sum()),
      }
      successful_splits = []
      split_invalid_counts = []
      if report["minimum"] >= 0:
        left_width = len(problem.left_basis)
        offsets = [problem.left_offset, problem.right_offset]
        directions = [list(problem.left_basis), list(problem.right_basis)]
        for side, start in ((0, 0), (1, left_width)):
          for local, weight in enumerate(directions[side]):
            index = start + local
            if (mask >> index) & 1:
              offsets[side] = (offsets[side] + weight) % 512
              directions[side][local] = (-weight) % 512
        side = int(duplicate >= left_width)
        local = duplicate - (left_width if side else 0)
        weight = directions[side][local]
        zero_words = words[zeros]
        for routed_weight in range(1, 512):
          kept_weight = (weight - routed_weight) % 512
          if not kept_weight:
            continue
          invalid_count = 0
          for word in zero_words:
            bits = tuple(int((word >> index) & 1) for index in range(n + 1))
            left = offsets[0] + sum(
              value * bits[index]
              for index, value in enumerate(directions[0])
            )
            right = offsets[1] + sum(
              value * bits[left_width + index]
              for index, value in enumerate(directions[1])
            )
            if side == 0:
              left += routed_weight * bits[n]
              left -= routed_weight * bits[duplicate]
            else:
              right += routed_weight * bits[n]
              right -= routed_weight * bits[duplicate]
            if left * right % 512 != 1:
              invalid_count += 1
          split_invalid_counts.append((invalid_count, kept_weight, routed_weight))
          if invalid_count == 0:
            successful_splits.append((kept_weight, routed_weight))
      report["successful_radix_splits"] = successful_splits
      report["best_radix_splits"] = sorted(split_invalid_counts)[:8]
      print(report)

  # Exhaust every gauge whose fields are already in [-1,1].  Only the rows
  # of the parent QUBO at energy zero or one can become new zero/negative
  # mismatch rows after a one-copy reroute, so the exact discriminator has
  # only 3,072 rows per gauge rather than the full two-million-row lift.
  parent_words, parent_energy = energies(*terms(encoding.coefficients, n))
  low_words = parent_words[parent_energy <= 1]
  low_energy = parent_energy[parent_energy <= 1]
  split = len(problem.left_basis)
  low_left = np.full(len(low_words), problem.left_offset, dtype=np.int64)
  low_right = np.full(len(low_words), problem.right_offset, dtype=np.int64)
  for index, weight in enumerate(problem.left_basis):
    low_left += weight * ((low_words >> index) & 1)
  for index, weight in enumerate(problem.right_basis):
    low_right += weight * ((low_words >> (split + index)) & 1)
  low_left %= 512
  low_right %= 512

  base_linear, base_pairs, _base_constant = terms(encoding.coefficients, n)
  matrix = np.zeros((n, n), dtype=np.int16)
  for (first, second), value in base_pairs.items():
    matrix[first, second] = matrix[second, first] = value
  base_linear = np.asarray(base_linear, dtype=np.int16)
  gauge_masks = []
  for start in range(0, 1 << n, 1 << 15):
    masks = np.arange(start, min(start + (1 << 15), 1 << n), dtype=np.uint32)
    fixed = ((masks[:, None] >> np.arange(n, dtype=np.uint32)) & 1).astype(np.int16)
    fields = (1 - 2 * fixed) * (base_linear + fixed @ matrix)
    eligible = (
      (np.max(np.abs(fields), axis=1) <= 2)
      & ((fields[:, 12] <= 1) | (fields[:, 13] <= 1))
    )
    gauge_masks.extend(int(value) for value in masks[eligible])

  successes = []
  for gauge_mask in gauge_masks:
    fixed = np.asarray([
      (gauge_mask >> index) & 1 for index in range(n)
    ], dtype=np.int16)
    gauge_fields = (1 - 2 * fixed) * (base_linear + fixed @ matrix)
    signs = [1 - 2 * ((gauge_mask >> index) & 1) for index in range(n)]
    for duplicate, other in ((12, 13), (13, 12)):
      if gauge_fields[duplicate] + 1 > 2:
        continue
      coupling = base_pairs[12, 13] * signs[12] * signs[13]
      routed_values = (
        (1, 2) if coupling == 3 else (-1, -2)
      )
      y = low_words ^ np.uint32(gauge_mask)
      duplicate_bit = ((y >> duplicate) & 1).astype(np.int16)
      other_bit = ((y >> other) & 1).astype(np.int16)
      difference_sign = 1 - 2 * duplicate_bit
      for routed in routed_values:
        lifted_energy = low_energy + 1 + routed * other_bit * difference_sign
        if np.any(lifted_energy < 0):
          continue
        zero = lifted_energy == 0
        if not np.any(zero):
          continue
        if np.any((low_left[zero] & 1) == 0):
          continue
        required = np.asarray([
          int(sign) * (pow(int(left), -1, 512) - int(right)) % 512
          for sign, left, right in zip(
            difference_sign[zero], low_left[zero], low_right[zero]
          )
        ], dtype=np.int16)
        if np.any(required != required[0]):
          continue
        routed_weight = int(required[0])
        local = duplicate - split
        old_weight = problem.right_basis[local]
        transformed_weight = (
          -old_weight if (gauge_mask >> duplicate) & 1 else old_weight
        ) % 512
        kept_weight = (transformed_weight - routed_weight) % 512
        if not routed_weight or not kept_weight:
          continue
        successes.append({
          "mask": gauge_mask,
          "duplicate": duplicate,
          "other": other,
          "coupling": coupling,
          "routed_coefficient": routed,
          "kept_coefficient": coupling - routed,
          "kept_weight": kept_weight,
          "routed_weight": routed_weight,
          "mismatch_zeros": int(zero.sum()),
        })
        print("SUCCESS", successes[-1], flush=True)
  print("exhaustive_gauges", len(gauge_masks), "successes", len(successes))


if __name__ == "__main__":
  main()
