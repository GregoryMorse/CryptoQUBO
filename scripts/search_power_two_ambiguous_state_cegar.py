#!/usr/bin/env python3
"""Search existential, ambiguous radix states for dyadic inverse leaves.

Deterministic state-chart searches choose one output word for every input.
A modular radix does not require that: if several bit strings encode the same
residue, a QUBO may choose whichever representative is easiest to expose.
This script uses a SAT master for exactly one representative per input and an
exact continuous LP/Farkas oracle for the global ideal-QUBO conditions.

The first target is exponent 11 with normalized radix
``(1,2,4,8,16,16,16,16)``.  Every nonlinear state has eight representations,
so the 15-variable relation has 128 fibers and 1024 selectable witnesses.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import bmat, csr_array


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = Path(__file__).resolve().parent
for directory in (ROOT, SCRIPTS):
  if str(directory) not in sys.path:
    sys.path.insert(0, str(directory))

from search_modular_codebook_cegar import IncrementalSatCodebookMaster


def nonlinear_state(
    exponent: int,
    mask: int,
    affine_constant: int = 1,
    affine_weights: tuple[int, ...] | None = None,
) -> int:
  modulus = 1 << exponent
  singleton = (
    tuple(affine_weights)
    if affine_weights is not None else
    tuple(
      (pow(1 + (1 << (index + 1)), -1, modulus) - 1) % modulus
      for index in range(exponent - 1)
    )
  )
  input_width = exponent - 4
  if len(singleton) < input_width:
    raise ValueError("affine shell has fewer weights than state inputs")
  inverse = pow(1 + 2 * mask, -1, modulus)
  affine = affine_constant + sum(
    singleton[index]
    for index in range(input_width) if mask & (1 << index)
  )
  remainder = (inverse - affine) % modulus
  if remainder % 64:
    raise AssertionError("nonlinear inverse remainder lost its factor 64")
  return remainder // 64


def parse_basis(text: str) -> tuple[int, ...]:
  result = tuple(int(item) for item in text.split(",") if item)
  if not result:
    raise argparse.ArgumentTypeError("state basis cannot be empty")
  return result


class AmbiguousStateCodebook:
  """Minimal interface needed by the persistent SAT selector master."""

  def __init__(
      self,
      exponent: int,
      basis: tuple[int, ...],
      seed: int,
      affine_constant: int = 1,
      affine_weights: tuple[int, ...] | None = None,
  ) -> None:
    self.exponent = exponent
    self.modulus = 1 << (exponent - 6)
    self.input_width = exponent - 4
    self.basis = tuple(weight % self.modulus for weight in basis)
    self.output_width = len(basis)
    self.width = self.input_width + self.output_width
    self.seed = seed
    self.affine_constant = affine_constant
    self.affine_weights = affine_weights
    self.preferred_rows: dict[int, int] = {}
    # Row IDs use the ordinary little-endian cube convention everywhere in
    # this script.  Construct the feature matrix in that same order; using
    # itertools.product here would silently reverse the coordinate order.
    rows = tuple(
      tuple((row >> bit) & 1 for bit in range(self.width))
      for row in range(1 << self.width)
    )
    first, second = np.triu_indices(self.width, 1)
    dense = np.asarray(rows, dtype=np.int8)
    self.feature_matrix = csr_array(np.concatenate((
      dense,
      dense[:, first] * dense[:, second],
      np.ones((len(rows), 1), dtype=np.int8),
    ), axis=1), dtype=float)
    self.full_feature_count = self.feature_matrix.shape[1]
    self.feature_orbits = tuple(
      (index,) for index in range(self.full_feature_count)
    )
    groups = []
    arithmetic_valid = np.zeros(len(rows), dtype=bool)
    for input_word in range(1 << self.input_width):
      inputs = tuple(
        (input_word >> bit) & 1 for bit in range(self.input_width)
      )
      target = nonlinear_state(
        exponent,
        input_word,
        affine_constant,
        affine_weights,
      ) % self.modulus
      candidates = []
      for outputs in itertools.product((0, 1), repeat=self.output_width):
        if sum(
            bit * weight for bit, weight in zip(outputs, self.basis)
        ) % self.modulus != target:
          continue
        row = sum(
          bit << index for index, bit in enumerate(inputs + outputs)
        )
        candidates.append(row)
        arithmetic_valid[row] = True
      if not candidates:
        raise ValueError(
          f"state radix misses residue {target} at input {input_word}"
        )
      groups.append(tuple(candidates))
      self.preferred_rows[len(groups) - 1] = min(
        candidates,
        key=lambda row: (
          sum(rows[row][self.input_width:]),
          rows[row][self.input_width:],
        ),
      )
      for row in candidates:
        assignment = rows[row]
        if assignment[:self.input_width] != inputs:
          raise AssertionError("candidate row/input index convention drifted")
        if sum(
            bit * weight
            for bit, weight in zip(
              assignment[self.input_width:], self.basis
            )
        ) % self.modulus != target:
          raise AssertionError("candidate row is not radix-valid")
    self.rows_by_group = tuple(groups)
    self.valid_rows = tuple(sorted({
      row for group in self.rows_by_group for row in group
    }))
    self.group_for_row = {
      row: group
      for group, rows in enumerate(self.rows_by_group) for row in rows
    }
    self.margin = np.where(arithmetic_valid, 0.0, 1.0)
    self.clauses: list[tuple[int, ...]] = []

  def compile_affine_cube_nogoods(
      self,
      master: IncrementalSatCodebookMaster,
      maximum: int | None = None,
  ) -> int:
    """Reject the withdrawn XOR-affine-plane clause compiler.

    XOR-zero planes do not in general have equal sums of the *real Boolean*
    degree-two features after an arbitrary XOR translation.  The earlier
    compiler confused algebraic degree over GF(2) with multilinear degree
    over the reals and could therefore add unsound nogoods.  Exact Farkas
    clauses remain valid; this shortcut must not be used.
    """
    raise RuntimeError(
      "the XOR-affine-plane compiler is unsound for real quadratic QUBOs"
    )
    if 4 * len(self.valid_rows) >= 1 << self.width:
      raise ValueError(
        "the affine-cube compiler cannot guarantee an invalid translate"
      )
    pairs_by_xor: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for first_index, first in enumerate(self.valid_rows):
      first_group = self.group_for_row[first]
      for second in self.valid_rows[first_index + 1:]:
        if first_group == self.group_for_row[second]:
          continue
        pairs_by_xor[first ^ second].append((first, second))
    compiled = 0
    batch: list[list[int]] = []

    def flush() -> None:
      if batch:
        master.solver.append_formula(batch)
        batch.clear()

    xor_values = sorted(
      pairs_by_xor,
      key=lambda value: (
        (value * 0x9E3779B1) ^ self.seed
      ) & 0xFFFFFFFF,
    )
    for xor_value in xor_values:
      pairs = pairs_by_xor[xor_value]
      for first_index, first_pair in enumerate(pairs):
        for second_pair in pairs[first_index + 1:]:
          quad = tuple(sorted(first_pair + second_pair))
          # Each XOR-zero plane has three pairings.  Retain only the pairing
          # of its two lexicographically adjacent pairs.
          if (
              first_pair != (quad[0], quad[1])
              or second_pair != (quad[2], quad[3])
          ):
            continue
          if len({self.group_for_row[row] for row in quad}) != 4:
            continue
          batch.append([
            -master.variable_for_row[row] for row in quad
          ])
          compiled += 1
          if len(batch) >= 10000:
            flush()
          if maximum is not None and compiled >= maximum:
            flush()
            return compiled
    flush()
    return compiled

  def primal(self, selected: tuple[int, ...]):
    zeros = self.feature_matrix[list(selected)]
    return linprog(
      np.zeros(self.feature_matrix.shape[1]),
      A_ub=-self.feature_matrix,
      b_ub=-self.margin,
      A_eq=zeros,
      b_eq=np.zeros(len(selected)),
      bounds=(None, None),
      method="highs",
    )

  def farkas_support(
      self, selected: tuple[int, ...]
  ) -> tuple[int, ...] | None:
    zeros = self.feature_matrix[list(selected)]
    row_count, feature_count = self.feature_matrix.shape
    group_count = len(selected)
    equality = bmat([
      [self.feature_matrix.T, zeros.T, -zeros.T],
      [csr_array(self.margin.reshape(1, -1)), None, None],
    ], format="csc")
    objective = np.concatenate((
      np.full(row_count, 1e-7),
      np.ones(2 * group_count),
    ))
    result = linprog(
      objective,
      A_eq=equality,
      b_eq=np.concatenate((np.zeros(feature_count), (1.0,))),
      bounds=(0.0, None),
      method="highs",
    )
    if result.status == 2:
      return None
    if result.x is None:
      raise RuntimeError(f"Farkas solve failed: {result.message}")
    positive = result.x[row_count:row_count + group_count]
    negative = result.x[row_count + group_count:]
    multipliers = positive - negative
    residual = np.max(np.abs(equality @ result.x - np.r_[
      np.zeros(feature_count), 1.0
    ]))
    if residual > 1e-7:
      raise RuntimeError(f"inaccurate Farkas certificate: {residual}")
    return tuple(
      group for group, value in enumerate(multipliers)
      if abs(value) > 1e-8
    )

  def shrink_core(
      self, selected: tuple[int, ...], support: tuple[int, ...]
  ) -> tuple[int, ...]:
    core = list(support)
    for group in support:
      if group not in core:
        continue
      trial = tuple(selected[index] for index in core if index != group)
      if self.primal(trial).status == 2:
        core.remove(group)
    return tuple(core)

  def verify(self, coefficients: tuple[float, ...]) -> tuple[bool, str]:
    energies = np.asarray(self.feature_matrix @ np.asarray(coefficients))
    violation = np.flatnonzero(energies < self.margin - 1e-7)
    if len(violation):
      return False, f"margin violation at row {int(violation[0])}"
    for group, rows in enumerate(self.rows_by_group):
      if not any(abs(energies[row]) <= 1e-7 for row in rows):
        return False, f"input fiber {group} lacks a zero"
    return True, "verified complete ambiguous state relation"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("exponent", type=int)
  parser.add_argument(
    "--state-basis", type=parse_basis,
    default=parse_basis("1,2,4,8,16,16,16,16"),
  )
  parser.add_argument("--iterations", type=int, default=10000)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--sat-backend", default="cadical195")
  parser.add_argument("--shrink-every", type=int, default=0)
  parser.add_argument(
    "--clause-source", type=Path,
    help="resume learned row-index nogoods from an earlier checkpoint",
  )
  parser.add_argument("--checkpoint-every", type=int, default=10)
  parser.add_argument(
    "--compile-affine-cubes", action="store_true",
    help="withdrawn: retained only to fail loudly on obsolete campaigns",
  )
  parser.add_argument(
    "--maximum-affine-cube-clauses", type=int,
    help="cap preloaded affine-cube clauses, ordered by seeded XOR class",
  )
  parser.add_argument("--output", type=Path, required=True)
  args = parser.parse_args()
  started = time.time()
  codebook = AmbiguousStateCodebook(
    args.exponent, args.state_basis, args.seed
  )
  if args.clause_source is not None:
    source = json.loads(args.clause_source.read_text(encoding="utf-8"))
    if tuple(source.get("state_basis", ())) != tuple(args.state_basis):
      parser.error("clause source uses a different state basis")
    codebook.clauses.extend(
      tuple(map(int, clause))
      for clause in source.get("learned_nogood_rows", ())
    )
  master = IncrementalSatCodebookMaster(
    codebook, codebook.clauses, backend=args.sat_backend
  )
  affine_cube_clauses = (
    codebook.compile_affine_cube_nogoods(
      master, args.maximum_affine_cube_clauses
    )
    if args.compile_affine_cubes else 0
  )
  history = []
  status = "iteration-limit"
  coefficients = None
  selected = None

  def write() -> None:
    payload = {
      "format": "cryptoqubo.power-two-ambiguous-state-cegar.v1",
      "status": status,
      "exponent": args.exponent,
      "state_modulus": codebook.modulus,
      "input_width": codebook.input_width,
      "state_basis": list(args.state_basis),
      "sat_backend": args.sat_backend,
      "state_coordinates": codebook.output_width,
      "information_state_width": args.exponent - 6,
      "exposure_overhead": codebook.output_width - (args.exponent - 6),
      "total_tile_variables": codebook.width,
      "input_fibers": len(codebook.rows_by_group),
      "representatives_per_fiber": sorted({
        len(rows) for rows in codebook.rows_by_group
      }),
      "iterations_completed": len(history),
      "learned_nogoods": len(codebook.clauses),
      "precompiled_affine_cube_nogoods": affine_cube_clauses,
      "learned_nogood_rows": [list(clause) for clause in codebook.clauses],
      "history": history,
      "coefficients": list(coefficients or ()),
      "selected_rows": list(selected or ()),
      "runtime_seconds": time.time() - started,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(args.output)

  try:
    for iteration in range(1, args.iterations + 1):
      selected = master.solve()
      if selected is None:
        status = "selector-master-unsat"
        break
      oracle_started = time.time()
      primal = codebook.primal(selected)
      if primal.status == 0:
        candidate = tuple(float(value) for value in primal.x)
        verified, message = codebook.verify(candidate)
        if not verified:
          raise RuntimeError(message)
        coefficients = candidate
        status = "positive-full-cube-margin"
        history.append({
          "iteration": iteration,
          "oracle": "feasible",
          "seconds": time.time() - oracle_started,
        })
        break
      support = codebook.farkas_support(selected)
      if support is None:
        raise RuntimeError(
          "oracle found neither a separator nor a Farkas certificate"
        )
      shrink = bool(
        args.shrink_every and iteration % args.shrink_every == 0
      )
      core = codebook.shrink_core(selected, support) if shrink else support
      clause = tuple(selected[group] for group in core)
      codebook.clauses.append(clause)
      master.add_nogood(clause)
      history.append({
        "iteration": iteration,
        "oracle": "infeasible",
        "farkas_support_groups": len(support),
        "learned_clause_rows": len(clause),
        "deletion_shrunk": shrink,
        "seconds": time.time() - oracle_started,
      })
      print(json.dumps(history[-1]), flush=True)
      if not clause:
        status = "forced-rows-infeasible"
        break
      if iteration % args.checkpoint_every == 0:
        write()
  finally:
    master.delete()
  write()
  print(json.dumps({
    "status": status,
    "iterations": len(history),
    "nogoods": len(codebook.clauses),
    "runtime_seconds": time.time() - started,
  }))


if __name__ == "__main__":
  main()
