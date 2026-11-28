#!/usr/bin/env python3
"""Find a codebook on one affine checksum hyperplane.

If every selected row satisfies ``a . x = c (mod q)``, every coefficient of
``a`` is nonzero, and ``q`` does not divide ``h``, then a balanced coordinate-
flip trade of half-size ``h`` is impossible.  Equal sums outside coordinate
``j`` would make the two checksum sums differ by ``h * a[j]`` modulo ``q``.
"""

from __future__ import annotations

import argparse
import math
import json
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(value) for value in text.split(",") if value)
  if not result:
    raise argparse.ArgumentTypeError("basis cannot be empty")
  return result


def search_checksum(
    groups,
    width: int,
    primes,
    trials: int,
    seed: int,
):
  rng = random.Random(seed)
  ordered_groups = tuple(sorted(groups.items()))
  best = None
  for prime in primes:
    if prime < 2:
      raise ValueError("checksum moduli must be at least two")
    for trial in range(trials):
      coefficients = tuple(
        rng.randrange(1, prime) for _ in range(width)
      )
      representatives_by_group = []
      coverage = [0] * prime
      for semantic, rows in ordered_groups:
        by_residue = {}
        for row in rows:
          residue = sum(
            coefficient * bit
            for coefficient, bit in zip(coefficients, row)
          ) % prime
          by_residue.setdefault(residue, tuple(row))
        representatives_by_group.append((semantic, by_residue))
        for residue in by_residue:
          coverage[residue] += 1
      constant = max(range(prime), key=lambda value: coverage[value])
      candidate = {
        "prime": prime,
        "constant": constant,
        "coefficients": coefficients,
        "covered_groups": coverage[constant],
        "total_groups": len(ordered_groups),
        "trial": trial,
      }
      if best is None or (
          candidate["covered_groups"], -prime, -trial
      ) > (
          best["covered_groups"], -best["prime"], -best["trial"]
      ):
        best = candidate
      if coverage[constant] != len(ordered_groups):
        continue
      representatives = {
        semantic: by_residue[constant]
        for semantic, by_residue in representatives_by_group
      }
      return candidate, representatives, best
  return None, None, best


def search_checksum_vectorized(
    groups,
    width: int,
    primes,
    trials: int,
    seed: int,
    batch_size: int = 1024,
):
  """Score many coefficient vectors at once with exact residue coverage."""
  import numpy as np

  ordered_groups = tuple(sorted(groups.items()))
  rows = []
  group_ids = []
  for group, (_semantic, choices) in enumerate(ordered_groups):
    rows.extend(choices)
    group_ids.extend((group,) * len(choices))
  row_matrix = np.asarray(rows, dtype=np.int16)
  group_ids = np.asarray(group_ids, dtype=np.int16)
  group_count = len(ordered_groups)
  rng = np.random.default_rng(seed)
  best = None
  for prime in primes:
    completed = 0
    while completed < trials:
      count = min(batch_size, trials - completed)
      coefficients = rng.integers(
        1, prime, size=(count, width), dtype=np.int16
      )
      residues = (row_matrix @ coefficients.T) % prime
      coverage = np.zeros((count, group_count, prime), dtype=bool)
      trial_indices = np.broadcast_to(
        np.arange(count, dtype=np.int32)[:, None], residues.T.shape
      )
      coverage[
        trial_indices,
        np.broadcast_to(group_ids[None, :], residues.T.shape),
        residues.T,
      ] = True
      scores = coverage.sum(axis=1)
      flat = int(np.argmax(scores))
      local_trial, constant = np.unravel_index(flat, scores.shape)
      covered = int(scores[local_trial, constant])
      candidate = {
        "prime": int(prime),
        "constant": int(constant),
        "coefficients": tuple(map(int, coefficients[local_trial])),
        "covered_groups": covered,
        "total_groups": group_count,
        "trial": completed + int(local_trial),
      }
      if best is None or (
          candidate["covered_groups"], -prime, -candidate["trial"]
      ) > (
          best["covered_groups"], -best["prime"], -best["trial"]
      ):
        best = candidate
      winners = np.argwhere(scores == group_count)
      if len(winners):
        local_trial, constant = map(int, winners[0])
        candidate = {
          "prime": int(prime),
          "constant": constant,
          "coefficients": tuple(map(int, coefficients[local_trial])),
          "covered_groups": group_count,
          "total_groups": group_count,
          "trial": completed + local_trial,
        }
        representatives = {}
        for semantic, choices in ordered_groups:
          representatives[semantic] = next(
            tuple(row) for row in choices
            if sum(
              coefficient * bit
              for coefficient, bit in zip(candidate["coefficients"], row)
            ) % prime == constant
          )
        return candidate, representatives, best
      completed += count
  return None, None, best


def modular_product_semantics(
    modulus: int,
    target: int,
) -> tuple[tuple[int, int], ...]:
  """Enumerate solutions of ``left * right = target (mod modulus)``.

  Solving one linear congruence for each left residue avoids a quadratic
  residue-pair scan and also handles composite moduli and nonunit targets.
  """
  result = []
  target %= modulus
  for left in range(modulus):
    divisor = math.gcd(left, modulus)
    if target % divisor:
      continue
    reduced_modulus = modulus // divisor
    if reduced_modulus == 1:
      first_right = 0
    else:
      first_right = (
        pow(left // divisor, -1, reduced_modulus)
        * (target // divisor)
      ) % reduced_modulus
    result.extend(
      (left, first_right + multiple * reduced_modulus)
      for multiple in range(divisor)
    )
  return tuple(result)


def operand_checksum_reachability_batch(
    basis,
    coefficients,
    modulus: int,
    checksum_modulus: int,
):
  """Return reachable ``(value mod p, checksum mod q)`` states for a batch."""
  import numpy as np

  coefficients = np.asarray(coefficients, dtype=np.int16)
  if coefficients.ndim != 2 or coefficients.shape[1] != len(basis):
    raise ValueError("coefficient batch has the wrong operand width")
  count = coefficients.shape[0]
  reachable = np.zeros(
    (count, modulus, checksum_modulus), dtype=bool
  )
  reachable[:, 0, 0] = True
  for digit, weight in enumerate(basis):
    previous = reachable
    updated = previous.copy()
    for coefficient in range(1, checksum_modulus):
      trials = np.flatnonzero(coefficients[:, digit] == coefficient)
      if len(trials):
        updated[trials] |= np.roll(
          previous[trials],
          shift=(int(weight) % modulus, coefficient),
          axis=(1, 2),
        )
    reachable = updated
  return reachable


def operand_checksum_witness(
    basis,
    coefficients,
    modulus: int,
    checksum_modulus: int,
    residue: int,
    checksum: int,
) -> tuple[int, ...]:
  """Reconstruct one subset-sum word for a reachable checksum state."""
  import numpy as np

  layers = []
  reachable = np.zeros((modulus, checksum_modulus), dtype=bool)
  reachable[0, 0] = True
  layers.append(reachable)
  for weight, coefficient in zip(basis, coefficients):
    reachable = reachable | np.roll(
      reachable,
      shift=(int(weight) % modulus, int(coefficient) % checksum_modulus),
      axis=(0, 1),
    )
    layers.append(reachable)
  residue %= modulus
  checksum %= checksum_modulus
  if not layers[-1][residue, checksum]:
    raise ValueError("requested operand checksum state is unreachable")
  bits = [0] * len(basis)
  for digit in range(len(basis) - 1, -1, -1):
    if layers[digit][residue, checksum]:
      continue
    bits[digit] = 1
    residue = (residue - int(basis[digit])) % modulus
    checksum = (
      checksum - int(coefficients[digit])
    ) % checksum_modulus
    if not layers[digit][residue, checksum]:
      raise AssertionError("checksum DP backtracking lost reachability")
  return tuple(bits)


def search_checksum_factorized_dp(
    problem: ExistentialModularMultiplicationProblem,
    primes,
    trials: int,
    seed: int,
    batch_size: int = 1024,
):
  """Search without enumerating combined left/right Boolean words.

  Each operand is summarized by only ``p*q`` reachable residue/checksum
  states.  One coefficient trial costs polynomial state-space work rather
  than ``2**(left_width + right_width)`` combined-row enumeration.
  """
  import numpy as np

  rng = np.random.default_rng(seed)
  semantics = modular_product_semantics(problem.modulus, problem.target)
  best = None
  left_width = len(problem.left_basis)
  right_width = len(problem.right_basis)
  width = left_width + right_width
  for prime in primes:
    if prime < 2:
      raise ValueError("checksum moduli must be at least two")
    completed = 0
    # Bound the two B*p*q reachability tensors independently of p.
    state_batch = max(1, 16_000_000 // (problem.modulus * prime))
    while completed < trials:
      count = min(batch_size, state_batch, trials - completed)
      coefficients = rng.integers(
        1, prime, size=(count, width), dtype=np.int16
      )
      left = operand_checksum_reachability_batch(
        problem.left_basis,
        coefficients[:, :left_width],
        problem.modulus,
        prime,
      )
      right = operand_checksum_reachability_batch(
        problem.right_basis,
        coefficients[:, left_width:],
        problem.modulus,
        prime,
      )
      represented_semantics = tuple(
        semantic for semantic in semantics
        if left[:, semantic[0], :].any()
        and right[:, semantic[1], :].any()
      )
      scores = np.zeros((count, prime), dtype=np.int32)
      checksum_indices = np.arange(prime)
      for left_residue, right_residue in represented_semantics:
        left_states = left[:, left_residue, :]
        right_states = right[:, right_residue, :]
        for constant in range(prime):
          scores[:, constant] += np.any(
            left_states
            & right_states[:, (constant - checksum_indices) % prime],
            axis=1,
          )
      flat = int(np.argmax(scores))
      local_trial, constant = np.unravel_index(flat, scores.shape)
      covered = int(scores[local_trial, constant])
      candidate = {
        "prime": int(prime),
        "constant": int(constant),
        "coefficients": tuple(map(int, coefficients[local_trial])),
        "covered_groups": covered,
        "total_groups": len(represented_semantics),
        "trial": completed + int(local_trial),
      }
      if best is None or (
          candidate["covered_groups"], -prime, -candidate["trial"]
      ) > (
          best["covered_groups"], -best["prime"], -best["trial"]
      ):
        best = candidate
      winners = np.argwhere(scores == len(represented_semantics))
      if len(winners):
        local_trial, constant = map(int, winners[0])
        coefficient_vector = tuple(map(int, coefficients[local_trial]))
        candidate = {
          "prime": int(prime),
          "constant": constant,
          "coefficients": coefficient_vector,
          "covered_groups": len(represented_semantics),
          "total_groups": len(represented_semantics),
          "trial": completed + local_trial,
        }
        left_coefficients = coefficient_vector[:left_width]
        right_coefficients = coefficient_vector[left_width:]
        left_states = left[local_trial]
        right_states = right[local_trial]
        representatives = {}
        for semantic in represented_semantics:
          left_residue, right_residue = semantic
          split_checksum = next(
            checksum for checksum in range(prime)
            if (
              left_states[left_residue, checksum]
              and right_states[
                right_residue, (constant - checksum) % prime
              ]
            )
          )
          left_word = operand_checksum_witness(
            problem.left_basis, left_coefficients,
            problem.modulus, prime, left_residue, split_checksum,
          )
          right_word = operand_checksum_witness(
            problem.right_basis, right_coefficients,
            problem.modulus, prime, right_residue,
            (constant - split_checksum) % prime,
          )
          representatives[semantic] = left_word + right_word
        return candidate, representatives, best
      completed += count
  return None, None, best


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--checksum-primes", type=int, nargs="+", default=(7, 11, 13))
  parser.add_argument("--trials", type=int, default=10_000)
  parser.add_argument("--batch-size", type=int, default=1024)
  parser.add_argument(
    "--search-mode",
    choices=("factorized-dp", "combined"),
    default="factorized-dp",
  )
  parser.add_argument("--seed", type=int, default=83100)
  parser.add_argument("--output", type=Path)
  args = parser.parse_args()
  if args.trials < 1:
    parser.error("trial count must be positive")
  problem = ExistentialModularMultiplicationProblem(
    args.modulus,
    args.target,
    args.left_basis,
    args.right_basis or args.left_basis,
  )
  groups = None
  if args.search_mode == "factorized-dp":
    candidate, representatives, best = search_checksum_factorized_dp(
      problem,
      tuple(args.checksum_primes),
      args.trials,
      args.seed,
      args.batch_size,
    )
  else:
    groups = problem.semantic_groups()
    candidate, representatives, best = search_checksum_vectorized(
      groups,
      problem.n,
      tuple(args.checksum_primes),
      args.trials,
      args.seed,
      args.batch_size,
    )
  status = "sat" if candidate is not None else "not_found"
  zero_witnesses = []
  if representatives is not None:
    for semantic, row in sorted(representatives.items()):
      if not problem.is_valid(row):
        raise RuntimeError("checksum search selected an invalid witness")
      if sum(
          coefficient * bit
          for coefficient, bit in zip(candidate["coefficients"], row)
      ) % candidate["prime"] != candidate["constant"]:
        raise RuntimeError("checksum witness does not lie on the hyperplane")
      zero_witnesses.append({
        "semantic": list(semantic),
        "original": list(row),
        "auxiliary": [],
      })
  result = {
    "format": "cryptoqubo.affine-checksum-codebook.v1",
    "status": status,
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": list(problem.left_basis),
    "right_basis": list(problem.right_basis),
    "original_bits": problem.n,
    "auxiliary_bits": 0,
    "search_mode": args.search_mode,
    "checksum": None if candidate is None else {
      "prime": candidate["prime"],
      "constant": candidate["constant"],
      "coefficients": list(candidate["coefficients"]),
      "trial": candidate["trial"],
      "protected_half_sizes": [
        size for size in range(1, candidate["prime"])
      ],
    },
    "best_coverage": best,
    "zero_witnesses": zero_witnesses,
    "proof_scope": (
      "For every protected half-size h and coordinate j, equal sums outside "
      "j would make the checksum sums differ by h*a[j] != 0 modulo q."
    ),
  }
  rendered = json.dumps(result, indent=2) + "\n"
  if args.output is not None:
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
  print(rendered, end="")


if __name__ == "__main__":
  main()
