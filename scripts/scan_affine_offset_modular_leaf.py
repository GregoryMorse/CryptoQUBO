#!/usr/bin/env python3
"""Scan affine origins for one fixed modular-radix direction pair.

The target is normalized to one.  Unit-target variants are exact radix
scalings and therefore must not be searched independently.  Each worker owns
offset-pair indices congruent to ``worker_index`` modulo ``worker_count`` and
appends one durable JSON record after every exact solve.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import itertools
import json
import math
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from sat_qubo.modular_qubo import synthesize_grouped_integer_existential_qubo
try:
  from sat_qubo.modular_qubo import verify_affine_modular_multiplication_qubo
except ImportError:  # Stable server checkout before affine tree support.
  verify_affine_modular_multiplication_qubo = None


@dataclass(frozen=True)
class AffineProblem:
  modulus: int
  target: int
  left_offset: int
  left_basis: tuple[int, ...]
  right_offset: int
  right_basis: tuple[int, ...]

  @property
  def n(self):
    return len(self.left_basis) + len(self.right_basis)

  def residues(self, original):
    split = len(self.left_basis)
    left = self.left_offset + sum(
      weight * bit for weight, bit in zip(self.left_basis, original[:split])
    )
    right = self.right_offset + sum(
      weight * bit for weight, bit in zip(self.right_basis, original[split:])
    )
    return left % self.modulus, right % self.modulus

  def is_valid(self, original):
    left, right = self.residues(original)
    return left * right % self.modulus == self.target

  def semantic_groups(self):
    """Return the complete represented unit-product semantics."""
    def representatives(offset, basis):
      result = {residue: [] for residue in range(self.modulus)}
      for bits in itertools.product((0, 1), repeat=len(basis)):
        value = offset + sum(weight * bit for weight, bit in zip(basis, bits))
        result[value % self.modulus].append(bits)
      return result

    if math.gcd(self.target, self.modulus) != 1:
      raise ValueError("the affine scan requires a unit target")
    left = representatives(self.left_offset, self.left_basis)
    right = representatives(self.right_offset, self.right_basis)
    groups = {}
    for residue in range(self.modulus):
      if math.gcd(residue, self.modulus) != 1:
        continue
      partner = self.target * pow(residue, -1, self.modulus) % self.modulus
      if not left[residue] or not right[partner]:
        raise ValueError("the affine chart misses a required unit semantic")
      groups[residue, partner] = tuple(
        left_bits + right_bits
        for left_bits in left[residue]
        for right_bits in right[partner]
      )
    return groups


def _verify(problem, coefficients):
  """Use the affine verifier when available, else its duck-typed equivalent."""
  if verify_affine_modular_multiplication_qubo is not None:
    return verify_affine_modular_multiplication_qubo(problem, coefficients, 0)
  from sat_qubo.modular_qubo import verify_existential_modular_multiplication_qubo
  return verify_existential_modular_multiplication_qubo(problem, coefficients, 0)


def radix(text: str) -> tuple[int, ...]:
  values = tuple(int(value) for value in text.split(",") if value.strip())
  if not values:
    raise argparse.ArgumentTypeError("a radix must contain at least one weight")
  return values


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("modulus", type=int)
  parser.add_argument("--left", type=radix, required=True)
  parser.add_argument("--right", type=radix, required=True)
  parser.add_argument("--bound", type=int, default=2)
  parser.add_argument("--timeout", type=float, default=20.0)
  parser.add_argument("--threads", type=int, default=1)
  parser.add_argument("--worker-index", type=int, default=0)
  parser.add_argument("--worker-count", type=int, default=1)
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  if not 0 <= args.worker_index < args.worker_count:
    parser.error("worker-index must lie in [0, worker-count)")

  args.output.parent.mkdir(parents=True, exist_ok=True)
  completed = set()
  if args.output.exists():
    for line in args.output.read_text(encoding="utf-8").splitlines():
      if line.strip():
        row = json.loads(line)
        completed.add((int(row["left_offset"]), int(row["right_offset"])))

  solved = sat = 0
  started = time.monotonic()
  with args.output.open("a", encoding="utf-8", buffering=1) as stream:
    for index in range(args.worker_index, args.modulus ** 2, args.worker_count):
      left_offset, right_offset = divmod(index, args.modulus)
      if (left_offset, right_offset) in completed:
        continue
      problem = AffineProblem(
        args.modulus, 1, left_offset, args.left,
        right_offset, args.right,
      )
      tick = time.monotonic()
      result = synthesize_grouped_integer_existential_qubo(
        problem,
        coefficient_bound=args.bound,
        timeout=args.timeout,
        threads=args.threads,
        seed=index,
        soft_memory_limit_gb=2.0,
      )
      verified = False
      verification = "no certificate"
      if result.coefficients:
        verified, verification, _witnesses = (
          _verify(problem, result.coefficients)
        )
        if not verified:
          raise AssertionError(verification)
        sat += 1
      record = {
        "format": "cryptoqubo.affine-offset-scan.v1",
        "modulus": args.modulus,
        "target": 1,
        "left_offset": left_offset,
        "left_basis": list(args.left),
        "right_offset": right_offset,
        "right_basis": list(args.right),
        "variables": problem.n,
        "coefficient_bound": args.bound,
        "status": result.status,
        "seconds": time.monotonic() - tick,
        "verified": verified,
        "verification": verification,
        "coefficients": list(result.coefficients),
      }
      stream.write(json.dumps(record, separators=(",", ":")) + "\n")
      solved += 1
      if verified:
        print(json.dumps(record), flush=True)
  print(json.dumps({
    "worker_index": args.worker_index,
    "solved": solved,
    "sat": sat,
    "seconds": time.monotonic() - started,
  }), flush=True)


if __name__ == "__main__":
  main()
