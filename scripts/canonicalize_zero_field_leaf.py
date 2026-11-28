#!/usr/bin/env python3
"""Compute a canonical minimum-L2 representative of one catalog leaf face.

The existential modular leaf is a union of fixed-codebook exposure cones, so
it has no single analytic center.  This script makes the scope precise: it
fixes every zero row stored by one complete zero-auxiliary catalog entry,
requires unit separation on every invalid Boolean row, requires nonnegative
energy on all other rows, and minimizes

    C**2 + sum_{i<j} J[i,j]**2

in the complement-invariant zero-field Ising coordinates

    E(s) = C + sum_{i<j} J[i,j] s[i] s[j].

The objective is strictly convex, hence the representative of this fixed face
is unique.  Constraints are generated lazily and the Boolean cube is scanned
in bounded NumPy chunks.  The resulting floating QP point is a structural
diagnostic, not a catalog certificate or a claim that the existential union
has been canonically gauged.
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
from pathlib import Path
import sys
import time
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem


def pair_indices(variable_count: int) -> tuple[tuple[int, int], ...]:
  return tuple(
    (first, second)
    for first in range(variable_count)
    for second in range(first + 1, variable_count)
  )


def spin_features(bits: Sequence[int]) -> tuple[int, ...]:
  spins = tuple(2 * int(bit) - 1 for bit in bits)
  return tuple(
    spins[first] * spins[second]
    for first, second in pair_indices(len(spins))
  )


def decode_fixed_product_minterms(
    minterms: Sequence[Sequence[int]],
    left_width: int,
    right_width: int,
) -> tuple[tuple[int, ...], ...]:
  """Decode legacy ``(left_word, right_word, output_word)`` cache rows."""
  rows = []
  for left_word, right_word, output_word in minterms:
    if int(output_word) != 0:
      raise ValueError("fixed-product cache minterms have a nonzero output word")
    rows.append(
      tuple((int(left_word) >> index) & 1 for index in range(left_width))
      + tuple((int(right_word) >> index) & 1
              for index in range(right_width))
    )
  return tuple(rows)


def residue_representatives(
    modulus: int, basis: Sequence[int]
) -> dict[int, tuple[tuple[int, ...], ...]]:
  """Enumerate raw radix words by represented residue."""
  result: dict[int, list[tuple[int, ...]]] = {
    residue: [] for residue in range(modulus)
  }
  for word in range(1 << len(basis)):
    bits = tuple((word >> index) & 1 for index in range(len(basis)))
    residue = sum(bit * int(weight) for bit, weight in zip(bits, basis))
    result[residue % modulus].append(bits)
  return {
    residue: tuple(words) for residue, words in result.items()
  }


def greedy_subset_word(
    value: int, basis: Sequence[int]
) -> tuple[int, ...]:
  """Largest-weight-first subset expansion of an ordinary integer value."""
  remainder = int(value)
  bits = [0] * len(basis)
  for index in range(len(basis) - 1, -1, -1):
    weight = int(basis[index])
    if weight <= remainder:
      bits[index] = 1
      remainder -= weight
  if remainder:
    raise ValueError(
      f"basis {tuple(basis)} is not greedy-complete at value {value}"
    )
  return tuple(bits)


def complement_paired_residue_code(
    modulus: int,
    basis: Sequence[int],
    policy: str,
) -> dict[int, tuple[int, ...]]:
  """Choose words with the exact rule ``g(-r) = complement(g(r))``."""
  if sum(map(int, basis)) % modulus:
    raise ValueError("complement-paired radix must sum to zero modulo n")
  supported = {
    "complement_greedy",
    "complement_lexicographic",
    "complement_reverse_lexicographic",
    "complement_minimum_hamming",
    "complement_maximum_hamming",
  }
  if policy not in supported:
    raise ValueError(f"unknown complement codebook rule {policy!r}")
  representatives = residue_representatives(modulus, basis)

  def choose(residue: int) -> tuple[int, ...]:
    if policy == "complement_greedy":
      return greedy_subset_word(residue, basis)
    words = representatives[residue]
    if policy == "complement_lexicographic":
      return min(words)
    if policy == "complement_reverse_lexicographic":
      return max(words)
    if policy == "complement_minimum_hamming":
      return min(words, key=lambda bits: (sum(bits), bits))
    return min(words, key=lambda bits: (-sum(bits), bits))

  result = {}
  for residue in range(1, modulus):
    negative = (-residue) % modulus
    anchor = min(residue, negative)
    anchor_word = choose(anchor)
    result[residue] = (
      anchor_word
      if residue == anchor else tuple(1 - bit for bit in anchor_word)
    )
    represented = sum(
      bit * int(weight) for bit, weight in zip(result[residue], basis)
    ) % modulus
    if represented != residue:
      raise AssertionError("complement-paired word has the wrong residue")
  return result


def complement_rule_zero_rows(
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int],
    policy: str,
) -> tuple[tuple[int, ...], ...]:
  """Return one uniformly selected raw inverse-pair word per nonzero residue."""
  left = complement_paired_residue_code(modulus, left_basis, policy)
  right = complement_paired_residue_code(modulus, right_basis, policy)
  return tuple(
    left[residue] + right[pow(residue, -1, modulus)]
    for residue in range(1, modulus)
  )


def toeplitz_low_rank_diagnostic(
    matrix: Sequence[Sequence[float]], left_width: int
) -> dict:
  """Fit separate LL, RR, and LR displacement channels and inspect residue."""
  matrix = np.asarray(matrix, dtype=float)
  variable_count = matrix.shape[0]
  if matrix.shape != (variable_count, variable_count):
    raise ValueError("coupling matrix must be square")
  right_width = variable_count - left_width
  approximation = np.zeros_like(matrix)
  channels: dict[str, dict[int, float]] = {}

  def fit(name: str, entries: list[tuple[int, int, int]]) -> None:
    by_displacement: dict[int, list[float]] = {}
    for first, second, displacement in entries:
      by_displacement.setdefault(displacement, []).append(
        float(matrix[first, second])
      )
    channel = {
      displacement: float(np.mean(values))
      for displacement, values in sorted(by_displacement.items())
    }
    channels[name] = channel
    for first, second, displacement in entries:
      approximation[first, second] = channel[displacement]
      approximation[second, first] = channel[displacement]

  fit("LL", [
    (first, second, second - first)
    for first in range(left_width)
    for second in range(first + 1, left_width)
  ])
  fit("RR", [
    (left_width + first, left_width + second, second - first)
    for first in range(right_width)
    for second in range(first + 1, right_width)
  ])
  fit("LR", [
    (first, left_width + second, second - first)
    for first in range(left_width)
    for second in range(right_width)
  ])
  residual = matrix - approximation
  singular_values = np.linalg.svd(residual, compute_uv=False)
  squared = singular_values ** 2
  total_squared = float(np.sum(squared))

  def energy_rank(fraction: float) -> int:
    if total_squared == 0:
      return 0
    return int(np.searchsorted(
      np.cumsum(squared), fraction * total_squared
    ) + 1)

  matrix_norm = float(np.linalg.norm(matrix))
  residual_norm = float(np.linalg.norm(residual))
  return {
    "channel_parameter_count": sum(len(values) for values in channels.values()),
    "channels": {
      family: {str(key): value for key, value in values.items()}
      for family, values in channels.items()
    },
    "matrix_frobenius_norm": matrix_norm,
    "residual_frobenius_norm": residual_norm,
    "relative_residual_frobenius": (
      residual_norm / matrix_norm if matrix_norm else 0.0
    ),
    "residual_singular_values": singular_values.tolist(),
    "residual_rank_tolerance_1e_8": int(np.sum(
      singular_values > max(1.0, singular_values[0] if len(singular_values) else 0.0)
      * 1e-8
    )),
    "rank_for_90_percent_residual_energy": energy_rank(0.90),
    "rank_for_99_percent_residual_energy": energy_rank(0.99),
  }


def canonicalize(
    modulus: int,
    *,
    cache_path: Path = DEFAULT_MODULAR_CACHE,
    initial_rows: int = 4096,
    separation_batch: int = 2048,
    chunk_rows: int = 65536,
    tolerance: float = 1e-8,
    timeout: float = 3600.0,
    threads: int = 4,
    soft_memory_limit_gb: float = 8.0,
    codebook_rule: str = "stored",
) -> dict:
  import gurobipy as gp

  entry = load_modular_cache(cache_path).get((modulus, 1, False))
  if entry is None:
    raise ValueError(f"catalog has no target-one leaf at modulus {modulus}")
  if entry[7]:
    raise ValueError("canonical zero-field audit requires zero auxiliaries")
  left_width, right_width = int(entry[0]), int(entry[1])
  left_basis, right_basis = tuple(entry[2]), tuple(entry[3])
  if modulus % 2 == 0:
    raise ValueError("the audited zero-field family is odd-modulus")
  if sum(left_basis) % modulus or sum(right_basis) % modulus:
    raise ValueError("operand bases must complement to zero modulo n")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, left_basis, right_basis
  )
  variable_count = problem.n
  pairs = pair_indices(variable_count)
  started = time.monotonic()
  model = gp.Model(f"canonical_zero_field_n{modulus}")
  model.Params.OutputFlag = 0
  model.Params.Threads = threads
  model.Params.SoftMemLimit = soft_memory_limit_gb
  model.Params.DualReductions = 0
  coupling = model.addVars(
    len(pairs), lb=-gp.GRB.INFINITY, name="J"
  )
  constant = model.addVar(lb=-gp.GRB.INFINITY, name="C")
  model.setObjective(
    constant * constant
    + gp.quicksum(coupling[index] * coupling[index]
                  for index in range(len(pairs))),
    gp.GRB.MINIMIZE,
  )

  def expression(bits: Sequence[int]):
    features = spin_features(bits)
    return constant + gp.quicksum(
      value * coupling[index]
      for index, value in enumerate(features) if value
    )

  # Cache minterms use the legacy compact layout
  # ``(left_raw_word, right_raw_word, output_raw_word)`` rather than a flat
  # Boolean row.  Fixed products leave the third word at zero.
  zero_rows = (
    decode_fixed_product_minterms(entry[5], left_width, right_width)
    if codebook_rule == "stored" else
    complement_rule_zero_rows(
      modulus, left_basis, right_basis, codebook_rule
    )
  )
  for row in zero_rows:
    model.addLConstr(expression(row), gp.GRB.EQUAL, 0.0)

  quotient_words = 1 << (variable_count - 1)
  active_words: set[int] = set()

  def bits_for_word(word: int) -> tuple[int, ...]:
    return tuple((word >> index) & 1 for index in range(variable_count))

  def add_global_word(word: int) -> None:
    if word in active_words:
      return
    bits = bits_for_word(word)
    threshold = 0.0 if problem.is_valid(bits) else 1.0
    model.addLConstr(expression(bits), gp.GRB.GREATER_EQUAL, threshold)
    active_words.add(word)

  stride = max(1, quotient_words // max(1, initial_rows))
  for word in range(0, quotient_words, stride):
    add_global_word(word)
  model.update()

  shifts = np.arange(variable_count, dtype=np.uint64)
  left_weights = np.asarray(left_basis, dtype=np.int64)
  right_weights = np.asarray(right_basis, dtype=np.int64)
  rounds = 0
  final_metrics = {}
  while True:
    remaining = timeout - (time.monotonic() - started)
    if remaining <= 0:
      status = "timeout"
      break
    model.Params.TimeLimit = remaining
    model.optimize()
    if model.Status not in (gp.GRB.OPTIMAL, gp.GRB.SUBOPTIMAL):
      status = (
        "timeout" if model.Status == gp.GRB.TIME_LIMIT else
        "infeasible" if model.Status == gp.GRB.INFEASIBLE else
        "failed"
      )
      solver_status = int(model.Status)
      break
    found_constant = float(constant.X)
    found_couplings = np.asarray([
      coupling[index].X for index in range(len(pairs))
    ], dtype=float)
    matrix = np.zeros((variable_count, variable_count), dtype=float)
    for value, (first, second) in zip(found_couplings, pairs):
      matrix[first, second] = matrix[second, first] = value

    worst: list[tuple[float, int]] = []
    minimum_invalid = math.inf
    minimum_valid = math.inf
    for start in range(0, quotient_words, chunk_rows):
      stop = min(start + chunk_rows, quotient_words)
      words = np.arange(start, stop, dtype=np.uint64)
      bits = (
        (words[:, np.newaxis] >> shifts[np.newaxis, :]) & 1
      ).astype(np.int8)
      spins = 2.0 * bits - 1.0
      energies = found_constant + 0.5 * np.sum(
        (spins @ matrix) * spins, axis=1
      )
      left = bits[:, :left_width] @ left_weights % modulus
      right = bits[:, left_width:] @ right_weights % modulus
      valid = left * right % modulus == 1
      if np.any(valid):
        minimum_valid = min(minimum_valid, float(np.min(energies[valid])))
      if np.any(~valid):
        minimum_invalid = min(
          minimum_invalid, float(np.min(energies[~valid]))
        )
      thresholds = (~valid).astype(float)
      deficits = thresholds - energies
      violating = np.flatnonzero(deficits > tolerance)
      for index in violating:
        item = (float(deficits[index]), int(words[index]))
        if len(worst) < separation_batch:
          heapq.heappush(worst, item)
        elif item > worst[0]:
          heapq.heapreplace(worst, item)
    final_metrics = {
      "minimum_valid_energy": minimum_valid,
      "minimum_invalid_energy": minimum_invalid,
      "maximum_selected_zero_error": max(
        abs(found_constant + sum(
          found_couplings[index] * feature
          for index, feature in enumerate(spin_features(row))
        )) for row in zero_rows
      ),
    }
    if not worst:
      status = "optimal"
      break
    for _deficit, word in worst:
      add_global_word(word)
    rounds += 1
    model.update()
    print(json.dumps({
      "modulus": modulus,
      "round": rounds,
      "active_rows": len(active_words),
      "worst_deficit": max(deficit for deficit, _word in worst),
      "seconds": round(time.monotonic() - started, 3),
    }), flush=True)

  result = {
    "analysis": "fixed-zero-face minimum-L2 zero-field representative",
    "modulus": modulus,
    "target": 1,
    "left_basis": list(left_basis),
    "right_basis": list(right_basis),
    "variable_count": variable_count,
    "stored_zero_rows": len(zero_rows),
    "codebook_rule": codebook_rule,
    "status": status,
    "solver_status": locals().get("solver_status"),
    "rounds": rounds,
    "active_global_rows": len(active_words),
    "seconds": round(time.monotonic() - started, 3),
    "normalization": "invalid margin >= 1",
    "scope_warning": (
      "unique only for the stored zero face; the existential union of "
      "codebook cones is not canonically gauged"
      if codebook_rule == "stored" else
      "unique only for this fixed uniform-rule face; infeasibility excludes "
      "the rule, not other codebooks"
    ),
  }
  if status == "optimal":
    result.update({
      "constant": found_constant,
      "couplings": found_couplings.tolist(),
      "coupling_matrix": matrix.tolist(),
      "objective_l2_squared": float(
        found_constant ** 2 + found_couplings @ found_couplings
      ),
      "energy_metrics": final_metrics,
      "toeplitz_low_rank": toeplitz_low_rank_diagnostic(
        matrix, left_width
      ),
    })
  model.dispose()
  return result


def save(path: Path, payload: dict) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--cache", type=Path, default=DEFAULT_MODULAR_CACHE)
  parser.add_argument("--initial-rows", type=int, default=4096)
  parser.add_argument("--separation-batch", type=int, default=2048)
  parser.add_argument("--chunk-rows", type=int, default=65536)
  parser.add_argument("--tolerance", type=float, default=1e-8)
  parser.add_argument("--timeout", type=float, default=3600.0)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=8.0)
  parser.add_argument(
    "--codebook-rule",
    choices=(
      "stored",
      "complement_greedy",
      "complement_lexicographic",
      "complement_reverse_lexicographic",
      "complement_minimum_hamming",
      "complement_maximum_hamming",
    ),
    default="stored",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  result = canonicalize(
    args.modulus,
    cache_path=args.cache,
    initial_rows=args.initial_rows,
    separation_batch=args.separation_batch,
    chunk_rows=args.chunk_rows,
    tolerance=args.tolerance,
    timeout=args.timeout,
    threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    codebook_rule=args.codebook_rule,
  )
  save(args.output, result)
  print(json.dumps({
    "modulus": args.modulus,
    "status": result["status"],
    "rounds": result["rounds"],
    "seconds": result["seconds"],
    "output": str(args.output),
  }))


if __name__ == "__main__":
  main()
