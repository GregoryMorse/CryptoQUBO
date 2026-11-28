#!/usr/bin/env python3
"""Search designed cyclic mother-sequence modular codebooks.

For a prime ``p`` and a radix whose positive weights sum to ``p``, write each
nonzero residue as ``g**t``.  Coordinates below ``cutoff`` are independent
antipodal sequences.  Coordinates at or above it are arithmetic shifts of one
mother sequence::

    F_j(t) = u_j(t)                         j < cutoff
    F_j(t) = s(t + (j-cutoff) * delta)      j >= cutoff
    u(t + (p-1)/2) = 1-u(t),  likewise s.

The first MILP asks only whether ``sum(weights[j] * F_j(t)) == g**t`` for all
``t``.  Each representation-feasible witness is then subjected to the full
fixed-codebook QUBO separation LP for rows ``F(t) || F(-t)``.  Thus a negative
representation result and a negative quadratic-separation result are never
conflated.

Sweeping primitive roots is redundant when every ``delta`` is swept: replacing
``g`` by ``g**a`` (with ``a`` a unit modulo ``p-1``) decimates the log
coordinate and replaces ``delta`` by ``a*delta``.
"""

from __future__ import annotations

import argparse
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
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_array, vstack

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _primitive_integer_coefficients,
  verify_existential_modular_multiplication_qubo,
)
from scripts.search_modular_codebook_cegar import CodebookCegar


def prime_factors(value: int) -> tuple[int, ...]:
  factors = []
  divisor = 2
  while divisor * divisor <= value:
    if value % divisor == 0:
      factors.append(divisor)
      while value % divisor == 0:
        value //= divisor
    divisor += 1 if divisor == 2 else 2
  if value > 1:
    factors.append(value)
  return tuple(factors)


def least_primitive_root(prime: int) -> int:
  order = prime - 1
  factors = prime_factors(order)
  for candidate in range(2, prime):
    if all(pow(candidate, order // factor, prime) != 1
           for factor in factors):
      return candidate
  raise ValueError(f"{prime} has no primitive root (is it prime?)")


def antipodal_literal(
    block: int, phase: int, half_period: int
) -> tuple[int, int, int]:
  """Return ``(constant, variable, sign)`` for an antipodal sequence bit."""
  period = 2 * half_period
  phase %= period
  if phase < half_period:
    return 0, block * half_period + phase, 1
  return 1, block * half_period + phase - half_period, -1


def coordinate_literal(
    coordinate: int,
    phase: int,
    *,
    cutoff: int,
    delta: int,
    width: int,
    half_period: int,
) -> tuple[int, int, int]:
  if not 0 <= cutoff < width:
    raise ValueError("cutoff must leave at least one mother-sequence coordinate")
  if coordinate < cutoff:
    return antipodal_literal(coordinate, phase, half_period)
  mother_block = cutoff
  shifted = phase + (coordinate - cutoff) * delta
  return antipodal_literal(mother_block, shifted, half_period)


def tied_coordinate_literal(
    coordinate: int,
    phase: int,
    *,
    tied_coordinates: Sequence[int],
    delta: int,
    width: int,
    half_period: int,
) -> tuple[int, int, int]:
  """Literal for an arbitrary shifted coordinate group, others remaining free."""
  tied = tuple(tied_coordinates)
  if len(tied) < 2 or len(set(tied)) != len(tied):
    raise ValueError("tied_coordinates must contain at least two distinct indices")
  if any(not 0 <= item < width for item in tied):
    raise ValueError("tied coordinate is outside the radix")
  free = tuple(item for item in range(width) if item not in set(tied))
  if coordinate in tied:
    mother_block = len(free)
    shifted = phase + tied.index(coordinate) * delta
    return antipodal_literal(mother_block, shifted, half_period)
  return antipodal_literal(free.index(coordinate), phase, half_period)


def offset_tied_coordinate_literal(
    coordinate: int,
    phase: int,
    *,
    tied_coordinates: Sequence[int],
    offsets: Sequence[int],
    width: int,
    half_period: int,
) -> tuple[int, int, int]:
  """Literal for a mother group with individually specified cyclic offsets."""
  tied = tuple(tied_coordinates)
  offsets = tuple(offsets)
  if len(tied) < 2 or len(tied) != len(offsets):
    raise ValueError("tied coordinates and offsets must have equal length >= 2")
  if len(set(tied)) != len(tied):
    raise ValueError("tied coordinates must be distinct")
  if any(not 0 <= item < width for item in tied):
    raise ValueError("tied coordinate is outside the radix")
  tied_set = set(tied)
  free = tuple(item for item in range(width) if item not in tied_set)
  if coordinate in tied_set:
    mother_block = len(free)
    shifted = phase + offsets[tied.index(coordinate)]
    return antipodal_literal(mother_block, shifted, half_period)
  return antipodal_literal(free.index(coordinate), phase, half_period)


def multi_mother_layout(
    width: int,
    groups: Sequence[Sequence[int]],
    offsets: Sequence[Sequence[int]],
) -> tuple[dict[int, tuple[int, int]], int]:
  """Map coordinates to ``(sequence block, shift)`` for many mothers."""
  normalized_groups = tuple(tuple(group) for group in groups)
  normalized_offsets = tuple(tuple(row) for row in offsets)
  if len(normalized_groups) != len(normalized_offsets):
    raise ValueError("mother groups and offset groups must have equal length")
  used = set()
  layout = {}
  for block, (group, group_offsets) in enumerate(
      zip(normalized_groups, normalized_offsets)
  ):
    if not group or len(group) != len(group_offsets):
      raise ValueError("each mother group needs one offset per coordinate")
    for coordinate, shift in zip(group, group_offsets):
      if not 0 <= coordinate < width or coordinate in used:
        raise ValueError("mother coordinates must be distinct and in range")
      used.add(coordinate)
      layout[coordinate] = block, int(shift)
  block_count = len(normalized_groups)
  for coordinate in range(width):
    if coordinate not in used:
      layout[coordinate] = block_count, 0
      block_count += 1
  return layout, block_count


def multi_mother_representation_system(
    prime: int,
    basis: Sequence[int],
    generator: int,
    groups: Sequence[Sequence[int]],
    offsets: Sequence[Sequence[int]],
) -> tuple[csr_array, np.ndarray]:
  """Build exact residue equations for several shifted mother sequences."""
  period = prime - 1
  half = period // 2
  layout, block_count = multi_mother_layout(len(basis), groups, offsets)
  matrix = np.zeros((period, block_count * half), dtype=np.int16)
  rhs = np.zeros(period, dtype=np.int16)
  for phase in range(period):
    constant = 0
    for coordinate, weight in enumerate(basis):
      block, shift = layout[coordinate]
      literal_constant, variable, sign = antipodal_literal(
        block, phase + shift, half
      )
      constant += int(weight) * literal_constant
      matrix[phase, variable] += int(weight) * sign
    rhs[phase] = pow(generator, phase, prime) - constant
  return csr_array(matrix), rhs


def decode_multi_mother_solution(
    values: Sequence[float],
    prime: int,
    basis: Sequence[int],
    groups: Sequence[Sequence[int]],
    offsets: Sequence[Sequence[int]],
) -> tuple[tuple[int, ...], ...]:
  bits = tuple(int(round(value)) for value in values)
  if any(bit not in (0, 1) for bit in bits):
    raise RuntimeError("representation MILP returned a non-Boolean solution")
  half = (prime - 1) // 2
  layout, _block_count = multi_mother_layout(len(basis), groups, offsets)
  return tuple(
    tuple(
      (lambda literal: literal[0] + literal[2] * bits[literal[1]])(
        antipodal_literal(
          layout[coordinate][0], phase + layout[coordinate][1], half
        )
      )
      for coordinate in range(len(basis))
    )
    for phase in range(prime - 1)
  )


def find_multi_mother_representation(
    prime: int,
    basis: Sequence[int],
    generator: int,
    groups: Sequence[Sequence[int]],
    offsets: Sequence[Sequence[int]],
    time_limit: float | None = None,
) -> tuple[str, tuple[tuple[int, ...], ...] | None, str]:
  matrix, rhs = multi_mother_representation_system(
    prime, basis, generator, groups, offsets
  )
  result = milp(
    np.zeros(matrix.shape[1]),
    integrality=np.ones(matrix.shape[1], dtype=np.uint8),
    bounds=Bounds(0.0, 1.0),
    constraints=LinearConstraint(matrix, rhs, rhs),
    options={} if time_limit is None else {"time_limit": time_limit},
  )
  if result.status == 2:
    return "infeasible", None, result.message
  if result.status != 0 or result.x is None:
    return "timeout_or_unknown", None, result.message
  words = decode_multi_mother_solution(
    result.x, prime, basis, groups, offsets
  )
  verify_representation(words, prime, basis, generator)
  return "feasible", words, result.message


def representation_system(
    prime: int,
    basis: Sequence[int],
    generator: int,
    cutoff: int,
    delta: int,
) -> tuple[csr_array, np.ndarray]:
  """Build exact integer equalities for the designed residue representation."""
  period = prime - 1
  half = period // 2
  width = len(basis)
  variable_count = (cutoff + 1) * half
  matrix = np.zeros((period, variable_count), dtype=np.int16)
  rhs = np.zeros(period, dtype=np.int16)
  for phase in range(period):
    constant = 0
    for coordinate, weight in enumerate(basis):
      literal_constant, variable, sign = coordinate_literal(
        coordinate,
        phase,
        cutoff=cutoff,
        delta=delta,
        width=width,
        half_period=half,
      )
      constant += int(weight) * literal_constant
      matrix[phase, variable] += int(weight) * sign
    rhs[phase] = pow(generator, phase, prime) - constant
  return csr_array(matrix), rhs


def tied_representation_system(
    prime: int,
    basis: Sequence[int],
    generator: int,
    tied_coordinates: Sequence[int],
    delta: int,
) -> tuple[csr_array, np.ndarray]:
  """Build representation equalities for an arbitrary tied coordinate group."""
  period = prime - 1
  half = period // 2
  width = len(basis)
  tied = tuple(tied_coordinates)
  variable_count = (width - len(tied) + 1) * half
  matrix = np.zeros((period, variable_count), dtype=np.int16)
  rhs = np.zeros(period, dtype=np.int16)
  for phase in range(period):
    constant = 0
    for coordinate, weight in enumerate(basis):
      literal_constant, variable, sign = tied_coordinate_literal(
        coordinate,
        phase,
        tied_coordinates=tied,
        delta=delta,
        width=width,
        half_period=half,
      )
      constant += int(weight) * literal_constant
      matrix[phase, variable] += int(weight) * sign
    rhs[phase] = pow(generator, phase, prime) - constant
  return csr_array(matrix), rhs


def offset_representation_system(
    prime: int,
    basis: Sequence[int],
    generator: int,
    tied_coordinates: Sequence[int],
    offsets: Sequence[int],
) -> tuple[csr_array, np.ndarray]:
  """Build equalities for an arbitrary-offset mother-sequence group."""
  period = prime - 1
  half = period // 2
  width = len(basis)
  tied = tuple(tied_coordinates)
  variable_count = (width - len(tied) + 1) * half
  matrix = np.zeros((period, variable_count), dtype=np.int16)
  rhs = np.zeros(period, dtype=np.int16)
  for phase in range(period):
    constant = 0
    for coordinate, weight in enumerate(basis):
      literal_constant, variable, sign = offset_tied_coordinate_literal(
        coordinate,
        phase,
        tied_coordinates=tied,
        offsets=offsets,
        width=width,
        half_period=half,
      )
      constant += int(weight) * literal_constant
      matrix[phase, variable] += int(weight) * sign
    rhs[phase] = pow(generator, phase, prime) - constant
  return csr_array(matrix), rhs


def decode_solution(
    values: Sequence[float],
    prime: int,
    basis: Sequence[int],
    cutoff: int,
    delta: int,
) -> tuple[tuple[int, ...], ...]:
  bits = tuple(int(round(value)) for value in values)
  if any(bit not in (0, 1) for bit in bits):
    raise RuntimeError("representation MILP returned a non-Boolean solution")
  half = (prime - 1) // 2
  width = len(basis)
  codewords = []
  for phase in range(prime - 1):
    word = []
    for coordinate in range(width):
      constant, variable, sign = coordinate_literal(
        coordinate,
        phase,
        cutoff=cutoff,
        delta=delta,
        width=width,
        half_period=half,
      )
      word.append(constant + sign * bits[variable])
    codewords.append(tuple(word))
  return tuple(codewords)


def decode_tied_solution(
    values: Sequence[float],
    prime: int,
    basis: Sequence[int],
    tied_coordinates: Sequence[int],
    delta: int,
) -> tuple[tuple[int, ...], ...]:
  bits = tuple(int(round(value)) for value in values)
  if any(bit not in (0, 1) for bit in bits):
    raise RuntimeError("representation MILP returned a non-Boolean solution")
  half = (prime - 1) // 2
  width = len(basis)
  codewords = []
  for phase in range(prime - 1):
    word = []
    for coordinate in range(width):
      constant, variable, sign = tied_coordinate_literal(
        coordinate,
        phase,
        tied_coordinates=tied_coordinates,
        delta=delta,
        width=width,
        half_period=half,
      )
      word.append(constant + sign * bits[variable])
    codewords.append(tuple(word))
  return tuple(codewords)


def decode_offset_solution(
    values: Sequence[float],
    prime: int,
    basis: Sequence[int],
    tied_coordinates: Sequence[int],
    offsets: Sequence[int],
) -> tuple[tuple[int, ...], ...]:
  bits = tuple(int(round(value)) for value in values)
  if any(bit not in (0, 1) for bit in bits):
    raise RuntimeError("representation MILP returned a non-Boolean solution")
  half = (prime - 1) // 2
  width = len(basis)
  codewords = []
  for phase in range(prime - 1):
    word = []
    for coordinate in range(width):
      constant, variable, sign = offset_tied_coordinate_literal(
        coordinate,
        phase,
        tied_coordinates=tied_coordinates,
        offsets=offsets,
        width=width,
        half_period=half,
      )
      word.append(constant + sign * bits[variable])
    codewords.append(tuple(word))
  return tuple(codewords)


def find_tied_representation(
    prime: int,
    basis: Sequence[int],
    generator: int,
    tied_coordinates: Sequence[int],
    delta: int,
    time_limit: float | None = None,
) -> tuple[str, tuple[tuple[int, ...], ...] | None, str]:
  """Decide one arbitrary tied-coordinate representation instance."""
  matrix, rhs = tied_representation_system(
    prime, basis, generator, tied_coordinates, delta
  )
  result = milp(
    np.zeros(matrix.shape[1]),
    integrality=np.ones(matrix.shape[1], dtype=np.uint8),
    bounds=Bounds(0.0, 1.0),
    constraints=LinearConstraint(matrix, rhs, rhs),
    options={} if time_limit is None else {"time_limit": time_limit},
  )
  if result.status == 2:
    return "infeasible", None, result.message
  if result.status != 0 or result.x is None:
    return "timeout_or_unknown", None, result.message
  codewords = decode_tied_solution(
    result.x, prime, basis, tied_coordinates, delta
  )
  verify_representation(codewords, prime, basis, generator)
  return "feasible", codewords, result.message


def find_offset_representation(
    prime: int,
    basis: Sequence[int],
    generator: int,
    tied_coordinates: Sequence[int],
    offsets: Sequence[int],
    time_limit: float | None = None,
) -> tuple[str, tuple[tuple[int, ...], ...] | None, str]:
  """Decide one arbitrary-offset mother representation instance."""
  matrix, rhs = offset_representation_system(
    prime, basis, generator, tied_coordinates, offsets
  )
  result = milp(
    np.zeros(matrix.shape[1]),
    integrality=np.ones(matrix.shape[1], dtype=np.uint8),
    bounds=Bounds(0.0, 1.0),
    constraints=LinearConstraint(matrix, rhs, rhs),
    options={} if time_limit is None else {"time_limit": time_limit},
  )
  if result.status == 2:
    return "infeasible", None, result.message
  if result.status != 0 or result.x is None:
    return "timeout_or_unknown", None, result.message
  codewords = decode_offset_solution(
    result.x, prime, basis, tied_coordinates, offsets
  )
  verify_representation(codewords, prime, basis, generator)
  return "feasible", codewords, result.message


def verify_representation(
    codewords: Sequence[Sequence[int]],
    prime: int,
    basis: Sequence[int],
    generator: int,
) -> None:
  period = prime - 1
  half = period // 2
  if len(codewords) != period:
    raise RuntimeError("wrong codeword count")
  for phase, word in enumerate(codewords):
    if tuple(1 - bit for bit in word) != tuple(codewords[(phase + half) % period]):
      raise RuntimeError(f"antipodal failure at phase {phase}")
    represented = sum(weight * bit for weight, bit in zip(basis, word))
    expected = pow(generator, phase, prime)
    if represented != expected:
      raise RuntimeError(
        f"representation failure at phase {phase}: {represented} != {expected}"
      )


def enumerate_representations(
    prime: int,
    basis: Sequence[int],
    generator: int,
    cutoff: int,
    delta: int,
    limit: int,
    seed: int,
    time_limit: float | None,
) -> tuple[str, list[tuple[tuple[int, ...], ...]], str]:
  matrix, rhs = representation_system(
    prime, basis, generator, cutoff, delta
  )
  variable_count = matrix.shape[1]
  nogoods: list[csr_array] = []
  lower = list(map(float, rhs))
  upper = list(map(float, rhs))
  rng = np.random.default_rng(seed)
  witnesses = []
  final_message = ""
  for sample in range(limit):
    constraints_matrix = matrix
    if nogoods:
      constraints_matrix = vstack((matrix, *nogoods), format="csr")
    objective = (
      np.zeros(variable_count)
      if sample == 0 else rng.uniform(-1.0, 1.0, variable_count)
    )
    result = milp(
      objective,
      integrality=np.ones(variable_count, dtype=np.uint8),
      bounds=Bounds(0.0, 1.0),
      constraints=LinearConstraint(
        constraints_matrix,
        np.asarray(lower, dtype=float),
        np.asarray(upper, dtype=float),
      ),
      options={} if time_limit is None else {"time_limit": time_limit},
    )
    final_message = result.message
    if result.status == 2:
      return (
        "infeasible" if not witnesses else "exhausted",
        witnesses,
        final_message,
      )
    if result.status != 0 or result.x is None:
      return "timeout_or_unknown", witnesses, final_message
    solution = tuple(int(round(value)) for value in result.x)
    codewords = decode_solution(
      solution, prime, basis, cutoff, delta
    )
    verify_representation(codewords, prime, basis, generator)
    witnesses.append(codewords)

    # Exclude this exact half-period assignment on the next solve.
    row = np.asarray([
      -1 if bit else 1 for bit in solution
    ], dtype=np.int8).reshape(1, -1)
    nogoods.append(csr_array(row))
    ones = sum(solution)
    lower.append(float(1 - ones))
    upper.append(np.inf)
  return "sample_limit", witnesses, final_message


def semantic_codebook(
    codewords: Sequence[Sequence[int]],
    prime: int,
    generator: int,
) -> dict[tuple[int, int], tuple[int, ...]]:
  period = prime - 1
  result = {}
  for phase in range(period):
    left = pow(generator, phase, prime)
    right = pow(generator, (-phase) % period, prime)
    result[(left, right)] = (
      tuple(codewords[phase]) + tuple(codewords[(-phase) % period])
    )
  return result


def parse_ints(raw: str) -> tuple[int, ...]:
  return tuple(int(value.strip()) for value in raw.split(",") if value.strip())


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--prime", type=int, default=53)
  parser.add_argument("--basis", default="1,1,1,2,4,8,16,20")
  parser.add_argument(
    "--cutoffs", default="0,1,2,3,4,5,6",
    help="comma-separated first coordinate of the shifted mother block",
  )
  parser.add_argument(
    "--deltas", default="all",
    help="comma-separated shifts, or 'all'",
  )
  parser.add_argument("--samples", type=int, default=2)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--representation-time-limit", type=float)
  parser.add_argument(
    "--qubo-candidates", type=int, default=24,
    help="maximum representation witnesses subjected to the full QUBO LP",
  )
  parser.add_argument(
    "--output", type=Path,
    default=ROOT / "research_results" / "fixed_modular_qubo"
    / "cyclic_mother_p53_20260803.json",
  )
  args = parser.parse_args()

  prime = args.prime
  basis = parse_ints(args.basis)
  if sum(basis) != prime:
    raise ValueError(
      "this exact-integer experiment requires positive basis weights summing to p"
    )
  generator = least_primitive_root(prime)
  cutoffs = parse_ints(args.cutoffs)
  deltas = (
    tuple(range(prime - 1))
    if args.deltas == "all" else parse_ints(args.deltas)
  )
  if any(not 0 <= cutoff < len(basis) for cutoff in cutoffs):
    raise ValueError("every cutoff must be in 0..width-1")

  started = time.time()
  scans = []
  candidate_queue = []
  for cutoff in cutoffs:
    for delta in deltas:
      status, witnesses, message = enumerate_representations(
        prime,
        basis,
        generator,
        cutoff,
        delta,
        args.samples,
        args.seed + 1009 * cutoff + delta,
        args.representation_time_limit,
      )
      scan = {
        "cutoff": cutoff,
        "delta": delta,
        "status": status,
        "witness_count": len(witnesses),
        "solver_message": message,
      }
      scans.append(scan)
      for sample, codewords in enumerate(witnesses):
        candidate_queue.append((cutoff, delta, sample, codewords, scan))
      print(
        f"representation cutoff={cutoff} delta={delta}: "
        f"{status}, witnesses={len(witnesses)}",
        flush=True,
      )

  problem = ExistentialModularMultiplicationProblem(
    prime, 1, tuple(basis), tuple(basis)
  )
  theory = None
  qubo_results = []
  for cutoff, delta, sample, codewords, scan in candidate_queue[
      :args.qubo_candidates
  ]:
    if theory is None:
      theory = CodebookCegar(problem)
    codebook = semantic_codebook(codewords, prime, generator)
    for semantic, row in codebook.items():
      if problem.residues(row) != semantic:
        raise RuntimeError(f"invalid designed representative for {semantic}")
    selected = tuple(
      theory.row_for_lifted[(codebook[semantic], ())]
      for semantic, _rows in theory.groups
    )
    lp_started = time.time()
    primal = theory.primal(selected)
    item = {
      "cutoff": cutoff,
      "delta": delta,
      "sample": sample,
      "lp_status": int(primal.status),
      "lp_message": primal.message,
      "seconds": time.time() - lp_started,
    }
    if primal.status == 0 and primal.x is not None:
      reduced = _primitive_integer_coefficients(primal.x)
      coefficients = tuple(
        int(round(value))
        for value in theory.expand_coefficients(reduced)
      )
      verified, verify_message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          problem, coefficients, 0
        )
      )
      item.update({
        "exact_integer_verified": verified,
        "verify_message": verify_message,
        "max_abs_coefficient": max(map(abs, coefficients)),
        "nonzero_coefficients": sum(value != 0 for value in coefficients),
      })
      if verified:
        item["coefficients"] = coefficients
    qubo_results.append(item)
    scan.setdefault("qubo_tests", []).append(item)
    print(
      f"QUBO cutoff={cutoff} delta={delta} sample={sample}: "
      f"LP status={primal.status}, exact={item.get('exact_integer_verified')}",
      flush=True,
    )

  payload = {
    "format": "cryptoqubo.cyclic-mother-codebook-search",
    "prime": prime,
    "target": 1,
    "basis": basis,
    "generator": generator,
    "generator_sweep_redundant": True,
    "ansatz": {
      "low_coordinates": "independent antipodal sequences",
      "high_coordinates": "one antipodal mother at arithmetic shifts",
      "right_readout": "same code at reflected exponent -t",
    },
    "samples_per_cutoff_delta": args.samples,
    "scans": scans,
    "qubo_results": qubo_results,
    "summary": {
      "representation_cases": len(scans),
      "representation_feasible_cases": sum(
        scan["witness_count"] > 0 for scan in scans
      ),
      "representation_witnesses": len(candidate_queue),
      "qubo_candidates_tested": len(qubo_results),
      "qubo_lp_feasible": sum(item["lp_status"] == 0 for item in qubo_results),
      "qubo_exact_verified": sum(
        item.get("exact_integer_verified", False) for item in qubo_results
      ),
      "elapsed_seconds": time.time() - started,
    },
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  print(json.dumps(payload["summary"], indent=2), flush=True)
  print(f"wrote {args.output}", flush=True)


if __name__ == "__main__":
  main()
