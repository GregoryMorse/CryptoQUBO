#!/usr/bin/env python3
"""Search a compact three-top-digit Hensel lift of a dyadic Q2 leaf.

For a verified target-one leaf modulo ``2**r``, lift each old radix weight
``w`` to either ``w`` or ``w + 2**r`` and append two copies of ``2**r`` to the
left operand and one copy to the right.  Each old zero row then has exactly two
target semantic lifts and two redundant representatives of each lift.  A
small Boolean selector chooses between those representatives; the resulting
fixed chart is tested by exhaustive lazy separation for an integer max-Q2
separator.

This is the exact 12 -> 15 -> 18 variable grammar recovered by projecting the
catalogued 128- and 256-modulus certificates.  It is deliberately a compact
Hensel-transition experiment, not an unrestricted radix search.
"""

from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from scripts.exactify_fixed_modular_candidate import (
  lazy_fixed_codebook_integer_qubo,
)


def parse_selector(text: str) -> tuple[str, tuple[int, ...]]:
  kind, _, tail = text.partition(":")
  if kind in {"zero", "one", "any"} and not tail:
    return kind, ()
  if kind in {"bit", "xor", "majority"} and tail:
    indices = tuple(int(value) for value in tail.split(","))
    expected = {"bit": 1, "xor": 2, "majority": 3}[kind]
    if len(indices) == expected:
      return kind, indices
  raise argparse.ArgumentTypeError(
    "selector must be any, zero, one, bit:i, xor:i,j, or majority:i,j,k"
  )


def selector_value(spec, parent: tuple[int, ...]) -> int:
  kind, indices = spec
  if kind == "zero":
    return 0
  if kind == "one":
    return 1
  values = tuple(parent[index] for index in indices)
  if kind == "bit":
    return values[0]
  if kind == "xor":
    return values[0] ^ values[1]
  if kind == "majority":
    return int(sum(values) >= 2)
  raise AssertionError(kind)


def parse_indices(text: str) -> tuple[int, ...]:
  if not text.strip():
    return ()
  try:
    values = tuple(int(value) for value in text.split(","))
  except ValueError as error:
    raise argparse.ArgumentTypeError(
      "lift indices must be comma-separated integers"
    ) from error
  if len(set(values)) != len(values) or min(values, default=0) < 0:
    raise argparse.ArgumentTypeError(
      "lift indices must be distinct nonnegative integers"
    )
  return values


def coefficient_index(variables: int, first: int, second: int | None = None):
  if second is None:
    return first
  if first > second:
    first, second = second, first
  if not 0 <= first < second < variables:
    raise ValueError("invalid quadratic coefficient coordinates")
  return (
    variables + first * (2 * variables - first - 1) // 2
    + second - first - 1
  )


def transition_tile_coefficients(parent, target, triple):
  """Fix the common three-coordinate topology seen at 128 and 256."""
  if triple is None:
    return None
  if len(set(triple)) != 3 or any(not 0 <= i < parent.n for i in triple):
    raise ValueError("transition triple must name three parent coordinates")
  left_width = len(parent.left_basis)
  new_equal_left = left_width
  new_state = left_width + 1
  new_equal_right = target.n - 1
  new_coordinates = (new_equal_left, new_state, new_equal_right)

  def target_coordinate(parent_coordinate):
    return (
      parent_coordinate if parent_coordinate < left_width
      else parent_coordinate + 2
    )

  fixed = {}
  for coordinate in new_coordinates:
    fixed[coefficient_index(target.n, coordinate)] = 1
    for other in range(target.n):
      if coordinate == other:
        continue
      fixed[coefficient_index(target.n, coordinate, other)] = 0
  fixed[coefficient_index(
    target.n, new_equal_left, new_equal_right,
  )] = -2
  positive, negative_first, negative_second = map(target_coordinate, triple)
  fixed[coefficient_index(target.n, new_state, positive)] = 2
  fixed[coefficient_index(target.n, new_state, negative_first)] = -2
  fixed[coefficient_index(target.n, new_state, negative_second)] = -2
  return fixed


def parent_certificate(exponent: int):
  modulus = 1 << exponent
  entry = load_modular_cache(
    ROOT / "sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json"
  ).get((modulus, 1, False))
  if entry is None or entry[7]:
    raise ValueError(f"no zero-auxiliary max-Q2 parent at modulus {modulus}")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 1, tuple(entry[2]), tuple(entry[3]), _coverage_proved=True,
  )
  coefficients = tuple(map(int, entry[6]))
  verified, message, _witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, coefficients, 0,
    )
  )
  if not verified:
    raise ValueError(f"parent certificate failed verification: {message}")
  zeros = tuple(
    bits for bits in itertools.product((0, 1), repeat=problem.n)
    if qubo_energy(coefficients, bits) == 0
  )
  if len(zeros) != modulus // 2:
    raise ValueError("the compact lift requires a bijective parent zero chart")
  return problem, coefficients, zeros


def lifted_codebook(exponent: int, selector, lift_indices=()):
  parent, coefficients, parent_zeros = parent_certificate(exponent)
  modulus = parent.modulus
  target_modulus = 2 * modulus
  left_width = len(parent.left_basis)
  if any(index >= parent.n for index in lift_indices):
    raise ValueError(
      f"lift index outside parent coordinate range 0..{parent.n - 1}"
    )
  lifted = set(lift_indices)
  left_basis = tuple(
    weight + (modulus if index in lifted else 0)
    for index, weight in enumerate(parent.left_basis)
  ) + (modulus, modulus)
  right_basis = tuple(
    weight + (modulus if left_width + index in lifted else 0)
    for index, weight in enumerate(parent.right_basis)
  ) + (modulus,)
  target = ExistentialModularMultiplicationProblem(
    target_modulus, 1, left_basis, right_basis, _coverage_proved=True,
  )
  candidates: dict[
    tuple[int, int], list[tuple[tuple[int, ...], tuple[int, ...]]]
  ] = {}
  for old in parent_zeros:
    old_left = old[:left_width]
    old_right = old[left_width:]
    for high_left_first, high_left_second, high_right in (
        itertools.product((0, 1), repeat=3)
    ):
      word = (
        old_left + (high_left_first, high_left_second)
        + old_right + (high_right,)
      )
      if not target.is_valid(word):
        continue
      semantic = target.residues(word)
      candidates.setdefault(semantic, []).append((old, word))
  required = {
    (unit, pow(unit, -1, target_modulus))
    for unit in range(1, target_modulus, 2)
  }
  if set(candidates) != required:
    raise AssertionError("three-digit lift did not cover every target unit")
  if set(map(len, candidates.values())) != {2}:
    raise AssertionError("each target semantic must have two representatives")
  codebook = {}
  candidate_groups = {}
  for semantic, rows in candidates.items():
    rows.sort(key=lambda item: item[1])
    candidate_groups[semantic] = tuple(row[1] for row in rows)
    choice = (
      0 if selector[0] == "any"
      else selector_value(selector, rows[0][0])
    )
    codebook[semantic] = rows[choice][1]
  return parent, coefficients, target, codebook, candidate_groups


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--source-exponent", type=int, default=8)
  parser.add_argument("--selector", type=parse_selector, default=("zero", ()))
  parser.add_argument(
    "--lift-indices", type=parse_indices, default=(),
    help=(
      "comma-separated parent-coordinate indices whose radix weights are "
      "lifted from w to w+2**r"
    ),
  )
  parser.add_argument(
    "--transition-triple", type=parse_indices,
    help=(
      "parent coordinates positive,negative,negative for the fixed local "
      "three-coordinate Hensel tile"
    ),
  )
  parser.add_argument("--timeout", type=float, default=300)
  parser.add_argument("--threads", type=int, default=4)
  parser.add_argument("--seed", type=int, default=20260815)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=100)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  parent, _parent_q, target, codebook, candidate_groups = lifted_codebook(
    args.source_exponent, args.selector, args.lift_indices,
  )
  encoding = lazy_fixed_codebook_integer_qubo(
    target, None if args.selector[0] == "any" else codebook,
    candidate_groups=(
      candidate_groups if args.selector[0] == "any" else None
    ),
    coefficient_bound=2, timeout=args.timeout,
    seed=args.seed, threads=args.threads,
    soft_memory_limit_gb=args.soft_memory_limit_gb,
    initial_rows=8192, separation_batch=8192,
    fixed_coefficients=transition_tile_coefficients(
      parent, target, args.transition_triple,
    ),
  )
  verified = False
  message = encoding.message
  if encoding.status == "sat":
    verified, message, _witnesses = (
      verify_existential_modular_multiplication_qubo(
        target, encoding.coefficients, 0,
      )
    )
    if not verified:
      raise AssertionError(message)
  recovered_codebook = {
    tuple(semantic): tuple(original)
    for semantic, original, _auxiliary in encoding.zero_witnesses
  }
  payload = {
    "format": "cryptoqubo.power-two-three-digit-hensel-lift.v1",
    "status": encoding.status,
    "verified": verified,
    "verification_message": message,
    "source_modulus": parent.modulus,
    "modulus": target.modulus,
    "target": 1,
    "selector": {
      "kind": args.selector[0], "indices": list(args.selector[1]),
    },
    "lift_indices": list(args.lift_indices),
    "transition_triple": (
      list(args.transition_triple)
      if args.transition_triple is not None else None
    ),
    "left_basis": list(target.left_basis),
    "right_basis": list(target.right_basis),
    "radix_variables": target.n,
    "auxiliary_bits": 0,
    "coefficient_bound": 2,
    "coefficients": list(encoding.coefficients),
    "max_abs_coefficient": (
      max(map(abs, encoding.coefficients), default=0)
      if encoding.coefficients else None
    ),
    "nnz": sum(value != 0 for value in encoding.coefficients),
    "zero_codebook": [
      {
        "semantic": list(semantic),
        "word": list(recovered_codebook.get(semantic, codebook[semantic])),
      }
      for semantic in sorted(codebook)
    ],
  }
  args.output.parent.mkdir(parents=True, exist_ok=True)
  temporary = args.output.with_suffix(args.output.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(args.output)
  print(json.dumps({
    key: payload[key] for key in (
      "status", "verified", "source_modulus", "modulus",
      "radix_variables", "max_abs_coefficient", "nnz",
    )
  }))


if __name__ == "__main__":
  main()
