#!/usr/bin/env python3
"""CEGAR search for zero-auxiliary fixed-modulus multiplication QUBOs.

The Boolean master chooses exactly one bit representative of every valid
semantic residue pair.  The theory oracle is an unbounded coefficient LP.  If
that LP is infeasible, a dual Farkas ray identifies the zero rows responsible;
a deletion pass shrinks them, and the resulting partial-codebook nogood is
learned by the master.  Thus coefficients remain continuous throughout the
search and may be scaled to integers only after a construction is found.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import itertools
import json
from pathlib import Path
import sys
import time
from typing import Mapping, Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import bmat, coo_array, csr_array

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  _features,
  _primitive_integer_coefficients,
  find_balanced_coordinate_flip_trades,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  qubo_energy,
  verify_existential_modular_multiplication_qubo,
)
from sat_qubo.modular_cache import load_modular_cache


def scheduled_balanced_half_sizes(
    half_sizes: Sequence[int], cadence: int, iteration: int
) -> tuple[int, ...]:
  """Return exact recognizer sizes scheduled for one 1-based iteration."""
  sizes = tuple(half_sizes)
  if cadence < 1:
    raise ValueError("balanced-flip largest cadence must be positive")
  if iteration < 1:
    raise ValueError("balanced-flip schedule iteration must be positive")
  if cadence == 1 or len(sizes) < 2 or iteration % cadence == 0:
    return sizes
  largest = max(sizes)
  return tuple(size for size in sizes if size != largest)


class CodebookCegar:
  def __init__(
      self,
      problem: ExistentialModularMultiplicationProblem,
      clauses: list[tuple[int, ...]] | None = None,
      *,
      auxiliary_bits: int = 0,
      seed: int = 0,
      active_semantics: Sequence[tuple[int, int]] | None = None,
      coordinate_symmetry_permutations: Sequence[Sequence[int]] = (),
      candidate_groups: Mapping[
        tuple[int, int], Sequence[Sequence[int]]
      ] | None = None,
      candidate_lifted_groups: Mapping[
        tuple[int, int],
        Sequence[tuple[Sequence[int], Sequence[int]]],
      ] | None = None,
      global_lifted_rows: Sequence[
        tuple[Sequence[int], Sequence[int]]
      ] | None = None,
      preferred_codebook: Mapping[
        tuple[int, int], Sequence[int]
      ] | None = None,
      preferred_lifted_codebook: Mapping[
        tuple[int, int], tuple[Sequence[int], Sequence[int]]
      ] | None = None,
  ) -> None:
    self.problem = problem
    self.auxiliary_bits = auxiliary_bits
    self.seed = seed
    originals = tuple(itertools.product((0, 1), repeat=problem.n))
    auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
    all_lifted = tuple(
      (original, auxiliary)
      for original in originals for auxiliary in auxiliaries
    )
    if global_lifted_rows is None:
      self.lifted = all_lifted
    else:
      self.lifted = tuple((
        tuple(map(int, original)), tuple(map(int, auxiliary))
      ) for original, auxiliary in global_lifted_rows)
      if len(set(self.lifted)) != len(self.lifted):
        raise ValueError("global lifted rows contain duplicates")
      allowed_lifted = set(all_lifted)
      if any(lifted not in allowed_lifted for lifted in self.lifted):
        raise ValueError("global lifted rows contain an invalid assignment")
    self.row_for_lifted = {
      lifted: row for row, lifted in enumerate(self.lifted)
    }
    full_feature_matrix = np.asarray([
      _features(original, auxiliary)
      for original, auxiliary in self.lifted
    ], dtype=float)
    total_variables = problem.n + auxiliary_bits
    terms = (
      *((index,) for index in range(problem.n)),
      *((first, second)
        for first in range(problem.n)
        for second in range(first + 1, problem.n)),
      *((original, problem.n + auxiliary)
        for auxiliary in range(auxiliary_bits)
        for original in range(problem.n)),
      *((problem.n + auxiliary,)
        for auxiliary in range(auxiliary_bits)),
      *((problem.n + first, problem.n + second)
        for first in range(auxiliary_bits)
        for second in range(first + 1, auxiliary_bits)),
      (),
    )
    if len(terms) != full_feature_matrix.shape[1]:
      raise AssertionError("feature term layout is inconsistent")
    term_index = {term: index for index, term in enumerate(terms)}
    permutations = []
    for raw_permutation in coordinate_symmetry_permutations:
      permutation = tuple(map(int, raw_permutation))
      if (
          len(permutation) != total_variables
          or set(permutation) != set(range(total_variables))
      ):
        raise ValueError("coordinate symmetry must be a variable permutation")
      if (
          any(permutation[index] >= problem.n for index in range(problem.n))
          or any(permutation[index] < problem.n
                 for index in range(problem.n, total_variables))
      ):
        raise ValueError("coordinate symmetry cannot mix original and auxiliary bits")
      for original in originals:
        transformed = tuple(original[permutation[index]]
                            for index in range(problem.n))
        if problem.is_valid(original) != problem.is_valid(transformed):
          raise ValueError("coordinate symmetry does not preserve the relation")
      permutations.append(permutation)

    parent = list(range(len(terms)))

    def find(index: int) -> int:
      while parent[index] != index:
        parent[index] = parent[parent[index]]
        index = parent[index]
      return index

    def union(first: int, second: int) -> None:
      first, second = find(first), find(second)
      if first != second:
        parent[second] = first

    for permutation in permutations:
      for index, term in enumerate(terms):
        transformed = tuple(sorted(permutation[coordinate] for coordinate in term))
        union(index, term_index[transformed])
    orbit_members: dict[int, list[int]] = defaultdict(list)
    for index in range(len(terms)):
      orbit_members[find(index)].append(index)
    self.feature_orbits = tuple(
      tuple(members) for _root, members in sorted(orbit_members.items())
    )
    self.full_feature_count = len(terms)
    self.feature_matrix = csr_array(np.column_stack([
      full_feature_matrix[:, orbit].sum(axis=1)
      for orbit in self.feature_orbits
    ]))
    self.margin = np.asarray([
      0.0 if problem.is_valid(original) else 1.0
      for original, _auxiliary in self.lifted
    ])
    semantic_groups = problem.semantic_groups()
    self.all_semantic_groups = semantic_groups
    if active_semantics is None:
      active = set(semantic_groups)
    else:
      active = {
        tuple(map(int, semantic)) for semantic in active_semantics
      }
      if not active:
        raise ValueError("at least one semantic group must be active")
      unknown = active - set(semantic_groups)
      if unknown:
        raise ValueError(f"unknown active semantic groups: {sorted(unknown)}")
    if candidate_groups is not None and candidate_lifted_groups is not None:
      raise ValueError(
        "use either unlifted or lifted candidate groups, not both"
      )
    normalized_lifted_candidates = None
    if candidate_lifted_groups is not None:
      if set(candidate_lifted_groups) != active:
        raise ValueError(
          "lifted candidate groups must name every active semantic pair "
          "exactly once"
        )
      normalized_lifted_candidates = {
        semantic: tuple((
          tuple(int(bit) for bit in original),
          tuple(int(bit) for bit in auxiliary),
        ) for original, auxiliary in rows)
        for semantic, rows in candidate_lifted_groups.items()
      }
      for semantic, rows in normalized_lifted_candidates.items():
        if not rows:
          raise ValueError(f"lifted candidate group {semantic} is empty")
        allowed = set(semantic_groups[semantic])
        for original, auxiliary in rows:
          if original not in allowed:
            raise ValueError(
              f"lifted candidate group {semantic} contains an invalid original"
            )
          if (
              len(auxiliary) != auxiliary_bits
              or any(bit not in (0, 1) for bit in auxiliary)
          ):
            raise ValueError(
              f"lifted candidate group {semantic} has an invalid auxiliary word"
            )
      selected_groups = {
        semantic: tuple(original for original, _auxiliary in rows)
        for semantic, rows in normalized_lifted_candidates.items()
      }
    elif candidate_groups is None:
      selected_groups = {
        semantic: semantic_groups[semantic] for semantic in active
      }
    else:
      if set(candidate_groups) != active:
        raise ValueError(
          "candidate groups must name every active semantic pair exactly once"
        )
      normalized_candidates = {
        semantic: tuple(tuple(int(bit) for bit in row) for row in rows)
        for semantic, rows in candidate_groups.items()
      }
      for semantic, rows in normalized_candidates.items():
        if not rows:
          raise ValueError(f"candidate group {semantic} is empty")
        allowed = set(semantic_groups[semantic])
        if any(row not in allowed for row in rows):
          raise ValueError(
            f"candidate group {semantic} contains an invalid representative"
          )
      selected_groups = normalized_candidates
    self.groups = tuple(sorted(selected_groups.items()))
    self.complete_semantics = len(self.groups) == len(semantic_groups)
    if normalized_lifted_candidates is None:
      self.rows_by_group = tuple(tuple(
        self.row_for_lifted[(original, auxiliary)]
        for original in rows for auxiliary in auxiliaries
      ) for _semantic, rows in self.groups)
    else:
      self.rows_by_group = tuple(tuple(
        self.row_for_lifted[lifted]
        for lifted in normalized_lifted_candidates[semantic]
      ) for semantic, _rows in self.groups)
    self.valid_rows = tuple(sorted({
      row for rows in self.rows_by_group for row in rows
    }))
    self.selector_for_row = {
      row: selector for selector, row in enumerate(self.valid_rows)
    }
    self.group_for_row = {
      row: group
      for group, rows in enumerate(self.rows_by_group)
      for row in rows
    }
    self.preferred_rows = {}
    if preferred_codebook is not None and preferred_lifted_codebook is not None:
      raise ValueError(
        "use either an unlifted or lifted preferred codebook, not both"
      )
    if preferred_codebook is not None:
      if set(preferred_codebook) != {
          semantic for semantic, _rows in self.groups
      }:
        raise ValueError(
          "preferred codebook must name every valid semantic pair exactly once"
        )
      for group, (semantic, _rows) in enumerate(self.groups):
        original = tuple(map(int, preferred_codebook[semantic]))
        lifted = (original, (0,) * auxiliary_bits)
        row = self.row_for_lifted.get(lifted)
        if row not in self.rows_by_group[group]:
          raise ValueError(
            f"preferred representative is not a candidate for {semantic}"
          )
        self.preferred_rows[group] = row
    if preferred_lifted_codebook is not None:
      selected_semantics = {
        semantic for semantic, _rows in self.groups
      }
      unknown = set(preferred_lifted_codebook) - selected_semantics
      if unknown:
        raise ValueError(
          f"preferred lifted codebook names inactive groups: {sorted(unknown)}"
        )
      group_for_semantic = {
        semantic: group
        for group, (semantic, _rows) in enumerate(self.groups)
      }
      for semantic, raw_lifted in preferred_lifted_codebook.items():
        original, auxiliary = raw_lifted
        lifted = (
          tuple(map(int, original)), tuple(map(int, auxiliary))
        )
        group = group_for_semantic[semantic]
        row = self.row_for_lifted.get(lifted)
        if row not in self.rows_by_group[group]:
          raise ValueError(
            f"preferred lifted representative is not a candidate for {semantic}"
          )
        self.preferred_rows[group] = row
    self.clauses = list(clauses or [])

  def zero_closure(
      self,
      coefficients: Sequence[float],
      *,
      tolerance: float = 1e-7,
  ) -> Mapping[
      tuple[int, int], tuple[tuple[int, ...], tuple[int, ...]]
  ]:
    """Return every semantic fiber that already has a zero-energy witness.

    This is useful for core-growth searches: only the active fibers were
    required to attain zero, but a feasible quadratic often closes many
    additional fibers automatically.  All auxiliary labels are considered.
    """
    coefficients = tuple(float(value) for value in coefficients)
    if len(coefficients) != self.feature_matrix.shape[1]:
      raise ValueError("coefficient vector has the wrong length")
    auxiliaries = tuple(
      itertools.product((0, 1), repeat=self.auxiliary_bits)
    )
    closure = {}
    for semantic, originals in self.all_semantic_groups.items():
      witness = None
      for original in originals:
        for auxiliary in auxiliaries:
          row = self.row_for_lifted[(tuple(original), tuple(auxiliary))]
          energy = float(self.feature_matrix[row] @ np.asarray(coefficients))
          if abs(energy) <= tolerance:
            witness = (tuple(original), tuple(auxiliary))
            break
        if witness is not None:
          break
      if witness is not None:
        closure[semantic] = witness
    return closure

  def expand_coefficients(
      self, coefficients: Sequence[float]
  ) -> tuple[float, ...]:
    """Expand coefficient-orbit values to the ordinary QUBO layout."""
    coefficients = tuple(coefficients)
    if len(coefficients) != len(self.feature_orbits):
      raise ValueError("coefficient vector has the wrong orbit count")
    expanded = [0.0] * self.full_feature_count
    for value, orbit in zip(coefficients, self.feature_orbits):
      for index in orbit:
        expanded[index] = value
    return tuple(expanded)

  def verify_active_qubo(
      self,
      coefficients: Sequence[float],
      *,
      tolerance: float = 1e-7,
  ) -> tuple[
      bool,
      str,
      Mapping[tuple[int, int], tuple[tuple[int, ...], tuple[int, ...]]],
  ]:
    """Verify global separation and zero coverage of the active fibers."""
    coefficients = tuple(float(value) for value in coefficients)
    if len(coefficients) != self.feature_matrix.shape[1]:
      return False, "coefficient vector has the wrong length", {}
    energies = np.asarray(self.feature_matrix @ np.asarray(coefficients))
    violation = np.flatnonzero(energies < self.margin - tolerance)
    if len(violation):
      return False, f"global margin violation at row {int(violation[0])}", {}
    closure = self.zero_closure(coefficients, tolerance=tolerance)
    missing = {
      semantic for semantic, _rows in self.groups
      if semantic not in closure
    }
    if missing:
      return False, f"active semantic fibers lack zeros: {sorted(missing)}", closure
    return True, "verified active semantic core", closure

  def add_all_disjoint_two_cycle_clauses(self) -> int:
    """Compile every cancelling pair of invalid two-cycle trades.

    Re-pairing the right codewords of two selected valid rows preserves all
    moments except the left/right cross block.  Its cross-moment delta is

        (left_1 - left_2) outer (right_1 - right_2).

    Two vertex-disjoint re-pairings with opposite deltas therefore form an
    exact quadratic trade.  Enumerating these pairs once is substantially
    stronger than waiting for CEGAR to rediscover one four-row clause for
    every proposed complete codebook.
    """
    if self.auxiliary_bits:
      raise ValueError(
        "unlifted two-cycle clauses are valid only at zero auxiliaries"
      )
    split = len(self.problem.left_basis)
    by_delta: dict[
      tuple[int, ...],
      list[tuple[int, int, int, int]],
    ] = defaultdict(list)
    for first_group in range(len(self.groups)):
      for second_group in range(first_group + 1, len(self.groups)):
        for first_row in self.rows_by_group[first_group]:
          first = self.lifted[first_row][0]
          first_left, first_right = first[:split], first[split:]
          for second_row in self.rows_by_group[second_group]:
            second = self.lifted[second_row][0]
            second_left, second_right = second[:split], second[split:]
            delta = tuple(
              (first_left[left] - second_left[left])
              * (first_right[right] - second_right[right])
              for left in range(split)
              for right in range(len(self.problem.right_basis))
            )
            if any(delta):
              by_delta[delta].append((
                first_group, second_group, first_row, second_row
              ))

    compiled: set[tuple[int, ...]] = set()
    visited: set[tuple[int, ...]] = set()
    for delta, first_pairs in by_delta.items():
      if delta in visited:
        continue
      opposite = tuple(-value for value in delta)
      visited.add(delta)
      visited.add(opposite)
      second_pairs = by_delta.get(opposite, ())
      if not second_pairs:
        continue
      for first_index, first in enumerate(first_pairs):
        candidates = (
          first_pairs[first_index + 1:]
          if delta == opposite else second_pairs
        )
        for second in candidates:
          if len({first[0], first[1], second[0], second[1]}) != 4:
            continue
          clause = tuple(sorted(
            row for group, row in (
              (first[0], first[2]),
              (first[1], first[3]),
              (second[0], second[2]),
              (second[1], second[3]),
            )
            if len(self.rows_by_group[group]) > 1
          ))
          compiled.add(clause)

    existing = set(self.clauses)
    new_clauses = sorted(compiled - existing, key=lambda row: (len(row), row))
    self.clauses.extend(new_clauses)
    return len(new_clauses)

  def add_all_disjoint_subcube_clauses(self) -> int:
    """Compile every disjoint-direction three-cube parity trade.

    Four selected rows form one parity half of a three-dimensional Boolean
    cube exactly when their XOR is zero and the three recovered direction
    masks are nonempty and pairwise disjoint.  The opposite parity half has
    identical moments through degree two.  Pairing candidate rows by their XOR
    enumerates these trades in roughly quadratic rather than quartic time.
    """
    if self.auxiliary_bits:
      raise ValueError(
        "unlifted subcube clauses are valid only at zero auxiliaries"
      )
    encoded = {
      row: sum(
        bit << index for index, bit in enumerate(self.lifted[row][0])
      )
      for row in self.valid_rows
    }
    pairs_by_xor: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for first_index, first in enumerate(self.valid_rows):
      first_group = self.group_for_row[first]
      for second in self.valid_rows[first_index + 1:]:
        if first_group == self.group_for_row[second]:
          continue
        pairs_by_xor[encoded[first] ^ encoded[second]].append((first, second))

    compiled: set[tuple[int, ...]] = set()
    seen_quads: set[tuple[int, ...]] = set()
    width = self.problem.n
    for pairs in pairs_by_xor.values():
      for first_index, first_pair in enumerate(pairs):
        for second_pair in pairs[first_index + 1:]:
          rows = tuple(sorted(first_pair + second_pair))
          if rows in seen_quads or len(set(rows)) != 4:
            continue
          groups = tuple(self.group_for_row[row] for row in rows)
          if len(set(groups)) != 4:
            continue
          seen_quads.add(rows)
          values = tuple(encoded[row] for row in rows)
          first = values[0]
          first_diff, second_diff, third_diff = (
            first ^ values[index] for index in range(1, 4)
          )
          directions = (
            first_diff & second_diff,
            first_diff & third_diff,
            second_diff & third_diff,
          )
          if not all(directions):
            continue
          if any(
              directions[first_index] & directions[second_index]
              for first_index in range(3)
              for second_index in range(first_index)
          ):
            continue
          if (
              first_diff != (directions[0] | directions[1])
              or second_diff != (directions[0] | directions[2])
              or third_diff != (directions[1] | directions[2])
          ):
            continue
          opposite_values = (
            first ^ directions[0],
            first ^ directions[1],
            first ^ directions[2],
            first ^ directions[0] ^ directions[1] ^ directions[2],
          )
          opposite_rows = tuple(
            tuple((value >> index) & 1 for index in range(width))
            for value in opposite_values
          )
          if any(self.problem.is_valid(row) for row in opposite_rows):
            continue
          clause = tuple(
            row for group, row in zip(groups, rows)
            if len(self.rows_by_group[group]) > 1
          )
          compiled.add(clause)

    existing = set(self.clauses)
    new_clauses = sorted(compiled - existing, key=lambda row: (len(row), row))
    self.clauses.extend(new_clauses)
    return len(new_clauses)

  def solve_master(self, iteration: int, timeout: float | None):
    row_entries: list[int] = []
    column_entries: list[int] = []
    values: list[float] = []
    lower: list[float] = []
    upper: list[float] = []

    def constraint(rows, lb, ub):
      index = len(lower)
      for row in rows:
        row_entries.append(index)
        column_entries.append(self.selector_for_row[row])
        values.append(1.0)
      lower.append(lb)
      upper.append(ub)

    for rows in self.rows_by_group:
      constraint(rows, 1.0, 1.0)
    for clause in self.clauses:
      if not clause:
        return None
      constraint(clause, -np.inf, len(clause) - 1.0)
    matrix = coo_array(
      (values, (row_entries, column_entries)),
      shape=(len(lower), len(self.valid_rows)),
    ).tocsc()
    rng = np.random.default_rng(self.seed + iteration)
    objective = rng.uniform(-1e-4, 1e-4, len(self.valid_rows))
    options = {"presolve": True}
    if timeout is not None:
      options["time_limit"] = max(0.0, timeout)
    result = milp(
      objective,
      integrality=np.ones(len(self.valid_rows), dtype=np.uint8),
      bounds=Bounds(0.0, 1.0),
      constraints=LinearConstraint(
        matrix, np.asarray(lower), np.asarray(upper)
      ),
      options=options,
    )
    if result.status == 2:
      return None
    if result.x is None:
      raise TimeoutError(result.message)
    selected = []
    for rows in self.rows_by_group:
      chosen = max(rows, key=lambda row: result.x[self.selector_for_row[row]])
      selected.append(chosen)
    return tuple(selected)

  def solve_master_csp(
      self,
      iteration: int = 0,
      timeout: float | None = None,
  ) -> tuple[int, ...] | None:
    """Solve the representative master as an exact finite-domain CSP.

    Every semantic group chooses one row.  A learned clause is a nogood:
    not all rows named by that clause may be chosen simultaneously.  This
    special structure needs neither a general MILP solver nor an optional SAT
    dependency.  Unit propagation removes the final forbidden choice of a
    nearly completed nogood, and minimum-remaining-values branching handles
    the residual search.

    ``None`` is a complete UNSAT result.  A timeout raises ``TimeoutError`` so
    callers never confuse a bounded search with a proof.
    """
    deadline = None if timeout is None else time.monotonic() + timeout
    domains = [set(rows) for rows in self.rows_by_group]
    nogoods: list[tuple[tuple[int, int], ...]] = []

    for clause in self.clauses:
      literals_by_group: dict[int, int] = {}
      tautology = False
      for row in clause:
        group = self.group_for_row[row]
        previous = literals_by_group.get(group)
        if previous is not None and previous != row:
          # Two distinct choices from one exactly-one group can never both be
          # selected, so the forbidden conjunction is already impossible.
          tautology = True
          break
        literals_by_group[group] = row
      if tautology:
        continue
      literals = tuple(sorted(literals_by_group.items()))
      # Singleton groups are always selected and can be removed from a
      # forbidden conjunction.  An empty remainder is a forced contradiction.
      literals = tuple(
        (group, row) for group, row in literals
        if len(self.rows_by_group[group]) > 1
      )
      if not literals:
        return None
      nogoods.append(literals)

    clauses_by_group: dict[int, list[int]] = defaultdict(list)
    for clause_index, clause in enumerate(nogoods):
      for group, _row in clause:
        clauses_by_group[group].append(clause_index)

    def check_timeout() -> None:
      if deadline is not None and time.monotonic() >= deadline:
        raise TimeoutError("finite-domain master timed out")

    def propagate(
        current_domains: list[set[int]],
        assigned: dict[int, int],
        queue: list[int],
    ) -> bool:
      while queue:
        check_timeout()
        changed_group = queue.pop()
        for clause_index in clauses_by_group.get(changed_group, ()):
          remaining: tuple[int, int] | None = None
          multiple_remaining = False
          safe = False
          for group, row in nogoods[clause_index]:
            if group in assigned:
              if assigned[group] != row:
                safe = True
                break
            elif row not in current_domains[group]:
              safe = True
              break
            elif remaining is None:
              remaining = (group, row)
            else:
              multiple_remaining = True
          if safe or multiple_remaining:
            continue
          if remaining is None:
            return False
          group, row = remaining
          current_domains[group].remove(row)
          if not current_domains[group]:
            return False
          if len(current_domains[group]) == 1 and group not in assigned:
            assigned[group] = next(iter(current_domains[group]))
            queue.append(group)
      return True

    # Fixed semantic groups are constants in the master.
    assigned = {
      group: next(iter(domain))
      for group, domain in enumerate(domains) if len(domain) == 1
    }
    if not propagate(domains, assigned, list(assigned)):
      return None

    # The iteration-dependent order gives CEGAR a cheap way to request a new
    # region without changing the logical problem.
    row_priority = {
      row: ((row * 0x9E3779B1) ^ (self.seed + iteration)) & 0xFFFFFFFF
      for row in self.valid_rows
    }

    def search(
        current_domains: list[set[int]],
        current_assignment: dict[int, int],
    ) -> tuple[int, ...] | None:
      check_timeout()
      if len(current_assignment) == len(self.rows_by_group):
        return tuple(
          current_assignment[group]
          for group in range(len(self.rows_by_group))
        )
      group = min(
        (
          group for group in range(len(self.rows_by_group))
          if group not in current_assignment
        ),
        key=lambda item: (
          len(current_domains[item]),
          -len(clauses_by_group.get(item, ())),
          item,
        ),
      )
      for row in sorted(current_domains[group], key=row_priority.__getitem__):
        next_domains = [set(domain) for domain in current_domains]
        next_domains[group] = {row}
        next_assignment = dict(current_assignment)
        next_assignment[group] = row
        if not propagate(
            next_domains, next_assignment, [group]
        ):
          continue
        result = search(next_domains, next_assignment)
        if result is not None:
          return result
      return None

    return search(domains, assigned)

  def primal(
      self,
      selected_groups: tuple[int, ...],
      timeout: float | None = None,
  ):
    zeros = self.feature_matrix[list(selected_groups)]
    options = None if timeout is None else {"time_limit": max(0.001, timeout)}
    return linprog(
      np.zeros(self.feature_matrix.shape[1]),
      A_ub=-self.feature_matrix,
      b_ub=-self.margin,
      A_eq=zeros,
      b_eq=np.zeros(len(selected_groups)),
      bounds=(None, None),
      method="highs",
      options=options,
    )

  def primal_on_global_rows(
      self,
      selected_groups: tuple[int, ...],
      global_rows: Sequence[int],
      timeout: float | None = None,
  ):
    """Check an explicit global-inequality subsystem without coefficient bounds.

    Infeasibility of this subsystem is a sound certificate for the full
    problem.  It also removes the artificial coefficient bounds used by the
    persistent Gurobi oracle before a numerical Farkas support becomes a SAT
    nogood.
    """
    rows = tuple(sorted(set(map(int, global_rows))))
    zeros = self.feature_matrix[list(selected_groups)]
    inequalities = self.feature_matrix[list(rows)]
    options = None if timeout is None else {"time_limit": max(0.001, timeout)}
    return linprog(
      np.zeros(self.feature_matrix.shape[1]),
      A_ub=-inequalities,
      b_ub=-self.margin[list(rows)],
      A_eq=zeros,
      b_eq=np.zeros(len(selected_groups)),
      bounds=(None, None),
      method="highs",
      options=options,
    )

  def farkas_support(
      self,
      selected: tuple[int, ...],
      timeout: float | None = None,
  ) -> tuple[int, ...] | None:
    zeros = self.feature_matrix[list(selected)]
    row_count, feature_count = self.feature_matrix.shape
    group_count = len(selected)
    normalization = csr_array(self.margin.reshape(1, -1))
    equality = bmat([
      [self.feature_matrix.T, zeros.T, -zeros.T],
      [normalization, None, None],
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
      options=(
        None if timeout is None
        else {"time_limit": max(0.001, timeout)}
      ),
    )
    if result.status == 1:
      raise TimeoutError(result.message)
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
    # Try variable groups before forced groups: the learned Boolean clause is
    # strongest when it names as few actual choices as possible.
    order = sorted(
      support,
      key=lambda group: len(self.rows_by_group[group]) == 1,
    )
    for group in order:
      if group not in core:
        continue
      trial = tuple(selected[index] for index in core if index != group)
      if self.primal(trial).status == 2:
        core.remove(group)
    if self.primal(tuple(selected[index] for index in core)).status != 2:
      raise RuntimeError("the shrunken Farkas support is not infeasible")
    return tuple(core)

  def learn(self, selected: tuple[int, ...]) -> tuple[int, ...] | None:
    support = self.farkas_support(selected)
    if support is None:
      result = self.primal(selected)
      if result.status != 0:
        raise RuntimeError(
          f"neither a primal solution nor a Farkas ray was found: {result.message}"
        )
      coefficients = tuple(float(value) for value in result.x)
      verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          self.problem, coefficients, self.auxiliary_bits, tolerance=1e-6
        )
      )
      if not verified:
        raise RuntimeError(f"invalid primal construction: {message}")
      return None
    core = self.shrink_core(selected, support)
    clause = tuple(
      selected[group]
      for group in core if len(self.rows_by_group[group]) > 1
    )
    self.clauses.append(clause)
    return core


class IncrementalSatCodebookMaster:
  """Persistent CDCL master for exactly-one representative selection.

  The older CSP master reconstructs its search tree after every theory
  conflict.  This adapter keeps one PySAT solver alive, so both explicit
  Farkas nogoods and the SAT solver's derived clauses survive every CEGAR
  iteration.
  """

  def __init__(
      self,
      codebook: CodebookCegar,
      clauses: Sequence[Sequence[int]] = (),
      *,
      backend: str = "cadical195",
  ) -> None:
    try:
      from pysat.card import CardEnc, EncType
      from pysat.solvers import Solver
    except ImportError as error:
      raise RuntimeError("incremental SAT requires python-sat") from error

    self.codebook = codebook
    self.variable_for_row = {
      row: index + 1 for index, row in enumerate(codebook.valid_rows)
    }
    self.row_for_variable = {
      variable: row for row, variable in self.variable_for_row.items()
    }
    self.solver = Solver(name=backend)
    self.phase_preferences = {}
    top = len(self.variable_for_row)
    for group, rows in enumerate(codebook.rows_by_group):
      literals = [self.variable_for_row[row] for row in rows]
      encoded = CardEnc.equals(
        lits=literals,
        bound=1,
        top_id=top,
        encoding=EncType.seqcounter,
      )
      top = encoded.nv
      self.solver.append_formula(encoded.clauses)
      preferred = codebook.preferred_rows.get(group)
      if preferred is None:
        preferred = min(
          rows,
          key=lambda row: (
            (
              (row * 0x9E3779B1)
              ^ (codebook.seed + group * 0x85EBCA77)
            ) & 0xFFFFFFFF,
            row,
          ),
        )
      for row in rows:
        variable = self.variable_for_row[row]
        self.phase_preferences[variable] = (
          variable if row == preferred else -variable
        )
    self.unsat = False
    for clause in clauses:
      self.add_nogood(clause)
    self.top_variable = top

  def add_nogood(self, rows: Sequence[int]) -> None:
    literals = [
      -self.variable_for_row[row]
      for row in rows
      if row in self.variable_for_row
    ]
    if not literals:
      self.unsat = True
      self.solver.add_clause([])
    else:
      self.solver.add_clause(literals)

  def add_preferred_exception_bound(self, maximum_exceptions: int) -> None:
    """Limit groups that depart from their preferred representative."""
    from pysat.card import CardEnc, EncType

    if maximum_exceptions < 0:
      raise ValueError("preferred exception bound cannot be negative")
    if len(self.codebook.preferred_rows) != len(self.codebook.rows_by_group):
      raise ValueError(
        "preferred exception bounds require one preference per group"
      )
    exceptions = []
    for group, rows in enumerate(self.codebook.rows_by_group):
      preferred = self.codebook.preferred_rows[group]
      exceptions.extend(
        self.variable_for_row[row] for row in rows if row != preferred
      )
    if maximum_exceptions < len(self.codebook.rows_by_group):
      encoded = CardEnc.atmost(
        lits=exceptions,
        bound=maximum_exceptions,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)

  def add_allowed_exception_bound(
      self,
      allowed_rows_by_group: Sequence[Sequence[int]],
      maximum_exceptions: int,
  ) -> None:
    """Limit groups choosing outside a set-valued structural preference."""
    from pysat.card import CardEnc, EncType

    if maximum_exceptions < 0:
      raise ValueError("allowed-set exception bound cannot be negative")
    if len(allowed_rows_by_group) != len(self.codebook.rows_by_group):
      raise ValueError("allowed row sets are not aligned with groups")
    exceptions = []
    for rows, raw_allowed in zip(
        self.codebook.rows_by_group, allowed_rows_by_group
    ):
      allowed = set(map(int, raw_allowed))
      if not allowed or not allowed.issubset(rows):
        raise ValueError("allowed row set is empty or contains a foreign row")
      exceptions.extend(
        self.variable_for_row[row] for row in rows if row not in allowed
      )
    if maximum_exceptions < len(self.codebook.rows_by_group):
      encoded = CardEnc.atmost(
        lits=exceptions,
        bound=maximum_exceptions,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)

  def add_global_complement_codebook_symmetry(self) -> None:
    """Pair semantic representatives by complementing every original bit."""
    modulus = self.codebook.problem.modulus
    group_for_semantic = {
      semantic: group
      for group, (semantic, _rows) in enumerate(self.codebook.groups)
    }
    for group, (semantic, _raw_rows) in enumerate(self.codebook.groups):
      partner_semantic = (
        (-semantic[0]) % modulus, (-semantic[1]) % modulus
      )
      partner_group = group_for_semantic.get(partner_semantic)
      if partner_group is None:
        raise ValueError("semantic fibers are not complement-closed")
      if group >= partner_group:
        continue
      partner_by_original = {}
      for partner_row in self.codebook.rows_by_group[partner_group]:
        partner_original = self.codebook.lifted[partner_row][0]
        partner_by_original.setdefault(partner_original, []).append(partner_row)
      for row in self.codebook.rows_by_group[group]:
        original = self.codebook.lifted[row][0]
        complemented = tuple(1 - bit for bit in original)
        partners = partner_by_original.get(complemented, ())
        if len(partners) != 1:
          raise ValueError(
            "complement symmetry requires one lifted candidate for each "
            "complemented original"
          )
        partner_row = partners[0]
        variable = self.variable_for_row[row]
        partner_variable = self.variable_for_row[partner_row]
        self.solver.add_clause([-variable, partner_variable])
        self.solver.add_clause([variable, -partner_variable])

  def add_square_output_factoring(
      self,
      input_width: int,
      max_output_exceptions: int,
  ) -> None:
    """Couple roots through one preferred raw word per square output."""
    from pysat.card import CardEnc, EncType

    if max_output_exceptions < 0:
      raise ValueError("output exception budget cannot be negative")
    groups_by_output: dict[int, list[int]] = defaultdict(list)
    output_word_for_row = {}
    for group, (semantic, _rows) in enumerate(self.codebook.groups):
      groups_by_output[semantic[1]].append(group)
      for row in self.codebook.rows_by_group[group]:
        original = self.codebook.lifted[row][0]
        output_word_for_row[row] = tuple(original[input_width:])

    exception_variables = []
    for output_residue, groups in sorted(groups_by_output.items()):
      words = sorted({
        output_word_for_row[row]
        for group in groups
        for row in self.codebook.rows_by_group[group]
      })
      output_variables = {}
      for word in words:
        self.top_variable += 1
        output_variables[word] = self.top_variable
        self.phase_preferences[self.top_variable] = -self.top_variable
      preferred_word = min(words, key=lambda word: (sum(word), word))
      preferred_variable = output_variables[preferred_word]
      self.phase_preferences[preferred_variable] = preferred_variable
      encoded = CardEnc.equals(
        lits=list(output_variables.values()),
        bound=1,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)

      for group in groups:
        self.top_variable += 1
        exception = self.top_variable
        exception_variables.append(exception)
        self.phase_preferences[exception] = -exception
        for row in self.codebook.rows_by_group[group]:
          self.solver.add_clause([
            -self.variable_for_row[row],
            output_variables[output_word_for_row[row]],
            exception,
          ])

    if max_output_exceptions < len(exception_variables):
      encoded = CardEnc.atmost(
        lits=exception_variables,
        bound=max_output_exceptions,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)

  def add_square_input_gray_factoring(
      self,
      input_width: int,
      max_non_gray_transitions: int,
  ) -> None:
    """Favor a cyclic one-bit walk through consecutive input residues."""
    from pysat.card import CardEnc, EncType

    if max_non_gray_transitions < 0:
      raise ValueError("Gray-transition exception budget cannot be negative")
    group_for_input = {
      semantic[0]: group
      for group, (semantic, _rows) in enumerate(self.codebook.groups)
    }
    modulus = self.codebook.problem.modulus
    exceptions = []
    for value in range(modulus):
      first_group = group_for_input[value]
      second_group = group_for_input[(value + 1) % modulus]
      self.top_variable += 1
      exception = self.top_variable
      exceptions.append(exception)
      self.phase_preferences[exception] = -exception
      for first_row in self.codebook.rows_by_group[first_group]:
        first = self.codebook.lifted[first_row][0][:input_width]
        for second_row in self.codebook.rows_by_group[second_group]:
          second = self.codebook.lifted[second_row][0][:input_width]
          if sum(left != right for left, right in zip(first, second)) != 1:
            self.solver.add_clause([
              -self.variable_for_row[first_row],
              -self.variable_for_row[second_row],
              exception,
            ])
    if max_non_gray_transitions < len(exceptions):
      encoded = CardEnc.atmost(
        lits=exceptions,
        bound=max_non_gray_transitions,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)

  def add_square_input_carry_factoring(
      self,
      input_width: int,
      max_total_hamming: int,
      *,
      cyclic: bool = False,
  ) -> int:
    """Bound the weighted carry walk through consecutive input residues.

    Unlike the older Gray/non-Gray counter, this charges the exact number of
    changed radix bits at each transition.  Input-word selector variables
    factor away output aliases, keeping the encoding proportional to the
    carry graph rather than to all complete square witnesses.

    The minimum possible graph cost is returned for diagnostics.
    """
    from pysat.card import CardEnc, EncType
    from sat_qubo.modular_qubo import RadixCarryGraph

    graph = RadixCarryGraph.build(
      self.codebook.problem.modulus,
      self.codebook.problem.input_basis,
    )
    minimum_cost, preferred_path = graph.shortest_walk(cyclic=cyclic)
    if max_total_hamming < minimum_cost:
      self.unsat = True
      self.solver.add_clause([])
      return minimum_cost

    group_for_input = {
      semantic[0]: group
      for group, (semantic, _rows) in enumerate(self.codebook.groups)
    }
    word_variables: dict[tuple[int, tuple[int, ...]], int] = {}
    for residue in range(graph.modulus):
      group = group_for_input[residue]
      rows_by_word: dict[tuple[int, ...], list[int]] = defaultdict(list)
      for row in self.codebook.rows_by_group[group]:
        word = tuple(self.codebook.lifted[row][0][:input_width])
        rows_by_word[word].append(row)
      for word, rows in sorted(rows_by_word.items()):
        self.top_variable += 1
        variable = self.top_variable
        word_variables[group, word] = variable
        preferred = word == preferred_path[residue]
        self.phase_preferences[variable] = (
          variable if preferred else -variable
        )
        for row in rows:
          row_variable = self.variable_for_row[row]
          self.solver.add_clause([-row_variable, variable])
          self.phase_preferences[row_variable] = (
            row_variable if preferred else -row_variable
          )
        self.solver.add_clause([
          -variable,
          *(self.variable_for_row[row] for row in rows),
        ])

    transitions = [
      (residue, (residue + 1) % graph.modulus)
      for residue in range(graph.modulus - (not cyclic))
    ]
    weighted_literals = []
    for first_residue, second_residue in transitions:
      first_group = group_for_input[first_residue]
      second_group = group_for_input[second_residue]
      for first in graph.layers[first_residue]:
        first_variable = word_variables[first_group, first]
        for second in graph.layers[second_residue]:
          second_variable = word_variables[second_group, second]
          cost = graph.edge_cost(first, second)
          if cost <= 0:
            raise AssertionError("distinct residues shared one raw word")
          self.top_variable += 1
          transition = self.top_variable
          self.phase_preferences[transition] = -transition
          self.solver.add_clause([-transition, first_variable])
          self.solver.add_clause([-transition, second_variable])
          self.solver.add_clause([
            -first_variable, -second_variable, transition
          ])
          # CardEnc is unweighted.  Equivalent, distinct aliases express the
          # exact edge multiplicity without depending on the optional pypblib.
          for _ in range(cost):
            self.top_variable += 1
            alias = self.top_variable
            self.phase_preferences[alias] = -alias
            self.solver.add_clause([-alias, transition])
            self.solver.add_clause([-transition, alias])
            weighted_literals.append(alias)

    if max_total_hamming < len(weighted_literals):
      encoded = CardEnc.atmost(
        lits=weighted_literals,
        bound=max_total_hamming,
        top_id=self.top_variable,
        encoding=EncType.seqcounter,
      )
      self.top_variable = encoded.nv
      self.solver.append_formula(encoded.clauses)
    return minimum_cost

  def solve(self) -> tuple[int, ...] | None:
    try:
      self.solver.set_phases(list(self.phase_preferences.values()))
    except NotImplementedError:
      # Some high-performance static backends (notably Kissat in PySAT) do
      # not expose phase hints.  The hints affect search order only, never
      # the encoded selector problem or its models.
      pass
    if self.unsat or not self.solver.solve():
      return None
    positive = {
      literal for literal in self.solver.get_model()
      if literal > 0 and literal in self.row_for_variable
    }
    selected = []
    for rows in self.codebook.rows_by_group:
      chosen = [
        row for row in rows if self.variable_for_row[row] in positive
      ]
      if len(chosen) != 1:
        raise RuntimeError("incremental SAT returned an invalid one-hot model")
      selected.append(chosen[0])
    return tuple(selected)

  def delete(self) -> None:
    self.solver.delete()


class PersistentGurobiCodebookTheory:
  """Warm-started bounded QUBO LP/dual oracle for an incremental SAT master."""

  def __init__(
      self,
      codebook: CodebookCegar,
      *,
      threads: int = 2,
      soft_memory_limit_gb: float = 2.0,
      coefficient_bound: float = 1_000_000.0,
      constraint_generation_batch: int = 0,
      coefficient_objective: str = "none",
      method: int = 1,
      presolve: int = 0,
      numeric_focus: int = 0,
      initial_global_rows: Sequence[int] = (),
      fill_cut_batch: bool = False,
  ) -> None:
    try:
      import gurobipy as gp
    except ImportError as error:
      raise RuntimeError("the persistent theory oracle requires Gurobi") from error

    self.gp = gp
    self.codebook = codebook
    self.model = gp.Model("persistent_codebook_theory")
    self.model.Params.OutputFlag = 0
    self.model.Params.Method = method
    self.model.Params.LPWarmStart = 2
    self.model.Params.Presolve = presolve
    self.model.Params.NumericFocus = numeric_focus
    self.model.Params.DualReductions = 0
    self.model.Params.InfUnbdInfo = 1
    self.model.Params.Threads = threads
    self.model.Params.SoftMemLimit = soft_memory_limit_gb
    self.features = codebook.feature_matrix.astype(float)
    self.margin = np.asarray(codebook.margin, dtype=float)
    self.constraint_generation_batch = int(constraint_generation_batch)
    self.fill_cut_batch = bool(fill_cut_batch)
    if self.constraint_generation_batch < 0:
      raise ValueError("constraint-generation batch cannot be negative")
    self.global_rows: set[int] = set()
    self.cut_rounds = 0
    feature_count = self.features.shape[1]
    self.inactive_zero_rhs = float(coefficient_bound * feature_count + 1)
    self.couplings = self.model.addMVar(
      feature_count,
      lb=-coefficient_bound,
      ub=coefficient_bound,
      name="coefficient",
    )
    if coefficient_objective == "none":
      self.model.setObjective(0.0)
    elif coefficient_objective == "linf":
      maximum = self.model.addVar(
        lb=0.0, ub=coefficient_bound, name="maximum_coefficient"
      )
      self.model.addConstr(self.couplings <= maximum)
      self.model.addConstr(-self.couplings <= maximum)
      self.model.setObjective(maximum, gp.GRB.MINIMIZE)
    elif coefficient_objective == "l1":
      magnitudes = self.model.addMVar(
        feature_count, lb=0.0, ub=coefficient_bound, name="magnitude"
      )
      self.model.addConstr(self.couplings <= magnitudes)
      self.model.addConstr(-self.couplings <= magnitudes)
      self.model.setObjective(magnitudes.sum(), gp.GRB.MINIMIZE)
    else:
      raise ValueError("unknown coefficient objective")
    if not self.constraint_generation_batch:
      self.model.addMConstr(
        self.features,
        self.couplings,
        gp.GRB.GREATER_EQUAL,
        self.margin,
        name="global",
      )
    self.zero_upper = {}
    for row in codebook.valid_rows:
      feature_row = np.asarray(
        self.features[[row]].todense()
      ).reshape(-1)
      self.zero_upper[row] = self.model.addConstr(
        feature_row @ self.couplings <= self.inactive_zero_rhs,
        name=f"candidate_zero_{row}",
      )
    self.active: tuple[int, ...] = ()
    if self.constraint_generation_batch and initial_global_rows:
      rows = tuple(sorted(set(map(int, initial_global_rows))))
      if rows and (rows[0] < 0 or rows[-1] >= self.features.shape[0]):
        raise ValueError("checkpoint contains an out-of-range theory row")
      self.model.addMConstr(
        self.features[list(rows)],
        self.couplings,
        gp.GRB.GREATER_EQUAL,
        self.margin[list(rows)],
        name="restored_global",
      )
      self.global_rows.update(rows)
    self.model.update()

  def check(
      self,
      selected: Sequence[int],
      timeout: float | None,
  ) -> tuple[str, tuple[float, ...] | tuple[int, ...]]:
    gp = self.gp
    for row in self.active:
      self.zero_upper[row].RHS = self.inactive_zero_rhs
    for row in selected:
      self.zero_upper[row].RHS = 0.0
    self.active = tuple(selected)
    deadline = None if timeout is None else time.monotonic() + timeout
    while True:
      remaining = None if deadline is None else deadline - time.monotonic()
      if remaining is not None and remaining <= 0:
        return "timeout", ()
      if remaining is not None:
        self.model.Params.TimeLimit = max(0.0, remaining)
      self.model.optimize()
      if self.model.Status == gp.GRB.INFEASIBLE:
        try:
          support = tuple(
            group
            for group, row in enumerate(selected)
            if abs(float(self.zero_upper[row].FarkasDual)) > 1e-9
          )
        except gp.GurobiError:
          # Barrier can detect infeasibility quickly but does not expose a
          # Farkas ray.  Re-solve the already assembled model with dual
          # simplex solely to obtain the exact-support candidate; the caller
          # still confirms that support with the unbounded rational oracle.
          remaining = None if deadline is None else deadline - time.monotonic()
          if remaining is not None and remaining <= 0:
            return "timeout", ()
          self.model.Params.Method = 1
          if remaining is not None:
            self.model.Params.TimeLimit = max(0.0, remaining)
          self.model.optimize()
          if self.model.Status in {gp.GRB.TIME_LIMIT, gp.GRB.MEM_LIMIT}:
            return "timeout", ()
          if self.model.Status != gp.GRB.INFEASIBLE:
            return "numerical", ()
          support = tuple(
            group
            for group, row in enumerate(selected)
            if abs(float(self.zero_upper[row].FarkasDual)) > 1e-9
          )
        return "unsat", support
      if self.model.Status in {gp.GRB.TIME_LIMIT, gp.GRB.MEM_LIMIT}:
        return "timeout", ()
      if self.model.Status == gp.GRB.NUMERIC:
        return "numerical", ()
      if self.model.Status != gp.GRB.OPTIMAL:
        raise RuntimeError(
          f"persistent Gurobi theory returned status {self.model.Status}"
        )
      coefficients = np.asarray(self.couplings.X, dtype=float)
      if not self.constraint_generation_batch:
        return "sat", tuple(map(float, coefficients))

      slack = self.margin - np.asarray(
        self.features @ coefficients
      ).reshape(-1)
      violated = np.flatnonzero(slack > 1e-7)
      if not len(violated):
        return "sat", tuple(map(float, coefficients))
      unseen = np.asarray([
        int(row) for row in violated if int(row) not in self.global_rows
      ], dtype=np.int64)
      if not len(unseen):
        # Every numerically violated row is already present.  Let Gurobi
        # report the numerical issue explicitly rather than loop forever.
        return "numerical", ()
      batch = min(self.constraint_generation_batch, len(unseen))
      if batch < len(unseen):
        indices = np.argpartition(slack[unseen], -batch)[-batch:]
        unseen = unseen[indices]
      violated_rows = tuple(map(int, unseen))
      proactive_rows: tuple[int, ...] = ()
      if self.fill_cut_batch and batch < self.constraint_generation_batch:
        available = np.ones(len(slack), dtype=bool)
        if self.global_rows:
          available[np.fromiter(
            self.global_rows, dtype=np.int64, count=len(self.global_rows),
          )] = False
        available[np.asarray(violated_rows, dtype=np.int64)] = False
        candidates = np.flatnonzero(available)
        fill = min(
          self.constraint_generation_batch - batch, len(candidates),
        )
        if fill:
          if fill < len(candidates):
            indices = np.argpartition(slack[candidates], -fill)[-fill:]
            candidates = candidates[indices]
          proactive_rows = tuple(map(int, candidates))
      rows = violated_rows + proactive_rows
      self.model.addMConstr(
        self.features[list(rows)],
        self.couplings,
        gp.GRB.GREATER_EQUAL,
        self.margin[list(rows)],
        name=f"global_cut_{len(self.global_rows)}",
      )
      self.global_rows.update(rows)
      self.cut_rounds += 1
      self.model.update()
      print(json.dumps({
        "theory_cut_round": self.cut_rounds,
        "added_global_rows": len(rows),
        "violated_rows_added": len(violated_rows),
        "proactive_rows_added": len(proactive_rows),
        "global_rows": len(self.global_rows),
        "remaining_violations_before_cut": len(violated),
        "maximum_violation": float(np.max(slack[list(violated_rows)])),
      }), flush=True)

  def shrink_support(
      self,
      selected: Sequence[int],
      support: Sequence[int],
      timeout: float | None,
  ) -> tuple[int, ...]:
    """Deletion-minimize a numerical support using warm-started LP checks."""
    deadline = None if timeout is None else time.monotonic() + timeout
    core = list(support)
    order = sorted(
      core,
      key=lambda group: len(self.codebook.rows_by_group[group]) == 1,
    )
    for group in order:
      if group not in core:
        continue
      remaining = (
        None if deadline is None else deadline - time.monotonic()
      )
      if remaining is not None and remaining <= 0:
        break
      trial_groups = [item for item in core if item != group]
      trial_rows = [selected[item] for item in trial_groups]
      status, _result = self.check(trial_rows, remaining)
      if status == "unsat":
        core.remove(group)
      elif status in {"timeout", "numerical"}:
        break
    return tuple(core)

  def delete(self) -> None:
    self.model.dispose()


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("a basis cannot be empty")
  return basis


def operand_swap_permutation(
    problem: ExistentialModularMultiplicationProblem,
    auxiliary_bits: int = 0,
) -> tuple[int, ...]:
  """Return the x/y coordinate swap, leaving latent coordinates fixed.

  The restriction to identical left and right radices makes this a literal
  Boolean-coordinate symmetry.  It is lossless for a nonredundant zero-
  auxiliary encoding, where every semantic residue has a unique Boolean word.
  With redundant radix words or auxiliaries it also restricts the selected
  representatives/latent labelling, so callers must request it explicitly.
  """
  if problem.left_basis != problem.right_basis:
    raise ValueError("operand-swap symmetry requires identical radices")
  width = len(problem.left_basis)
  if problem.n != 2 * width:
    raise ValueError("operand-swap symmetry requires two equal-width operands")
  return (
    *range(width, 2 * width),
    *range(width),
    *range(problem.n, problem.n + auxiliary_bits),
  )


def save_checkpoint(
    path: Path,
    problem: ExistentialModularMultiplicationProblem,
    solver: CodebookCegar,
    iterations: int,
    status: str,
    coefficients: tuple[float, ...] = (),
    extra: Mapping[str, object] | None = None,
) -> None:
  payload = {
    "modulus": problem.modulus,
    "target": problem.target,
    "left_basis": problem.left_basis,
    "right_basis": problem.right_basis,
    "auxiliary_bits": solver.auxiliary_bits,
    "iterations": iterations,
    "status": status,
    "clauses": solver.clauses,
    "coefficients": coefficients,
  }
  if extra:
    payload.update(extra)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
  temporary.replace(path)


def main() -> None:
  started = time.monotonic()
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--auxiliary-bits", type=int, default=0)
  parser.add_argument(
    "--operand-swap-symmetry",
    action="store_true",
    help=(
      "identify QUBO coefficients under x/y exchange; sound for finding "
      "certificates, but a potentially restrictive representative/latent-"
      "labelling ansatz when the radix is redundant or auxiliaries are used"
    ),
  )
  parser.add_argument(
    "--semantic-lefts",
    help=(
      "comma-separated left residues whose valid semantic fibers must "
      "attain zero; omitted valid fibers remain globally nonnegative"
    ),
  )
  parser.add_argument(
    "--semantic-pairs",
    help=(
      "comma-separated left:right semantic fibers required to attain zero; "
      "this is finer than --semantic-lefts for nonunit targets"
    ),
  )
  parser.add_argument(
    "--source-moduli",
    help=(
      "comma-separated equal-width zero-auxiliary catalog moduli whose "
      "energies rank a restricted candidate ensemble"
    ),
  )
  parser.add_argument("--source-target", type=int, default=1)
  parser.add_argument(
    "--candidate-top-k",
    type=int,
    default=8,
    help="ensemble-ranked candidates retained per semantic group",
  )
  parser.add_argument(
    "--candidate-groups-file", type=Path,
    help=(
      "explicit per-semantic candidate rows from an external structural "
      "ranker; incompatible with --source-moduli"
    ),
  )
  parser.add_argument("--iterations", type=int, default=100)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument(
    "--master",
    choices=("sat", "csp", "milp"),
    default="sat",
    help=(
      "persistent CDCL is preferred; csp and milp retain the reference "
      "rebuilding masters"
    ),
  )
  parser.add_argument(
    "--sat-backend",
    default="cadical195",
    help="PySAT backend used by the persistent representative master",
  )
  parser.add_argument(
    "--sat-rebuild-every",
    type=int,
    default=0,
    help=(
      "rebuild the persistent SAT master from explicit clauses every N "
      "iterations; zero retains one CDCL instance"
    ),
  )
  parser.add_argument(
    "--theory-backend",
    choices=("scipy", "gurobi"),
    default="gurobi",
    help=(
      "persistent Gurobi dual-simplex theory or exact SciPy reconstruction"
    ),
  )
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=4.0)
  parser.add_argument(
    "--theory-cut-batch",
    type=int,
    default=0,
    help=(
      "when positive, add only this many most-violated global energy rows "
      "per exact Gurobi LP round instead of loading all 2^n rows upfront"
    ),
  )
  parser.add_argument(
    "--theory-fill-cut-batch", action="store_true",
    help=(
      "when fewer rows are violated than the cut batch, fill it with the "
      "highest-slack unseen rows to avoid reactive one-row exchange tails"
    ),
  )
  parser.add_argument(
    "--theory-coefficient-objective",
    choices=("none", "linf", "l1"),
    default="none",
    help="secondary coefficient objective used by the persistent Gurobi LP",
  )
  parser.add_argument(
    "--theory-coefficient-bound", type=float, default=1_000_000.0,
    help="symmetric coefficient bound used by the persistent Gurobi LP",
  )
  parser.add_argument(
    "--theory-method", type=int, choices=(-1, 0, 1, 2, 3, 4, 5), default=1,
    help="Gurobi LP Method parameter; default 1 is dual simplex",
  )
  parser.add_argument(
    "--theory-presolve", type=int, choices=(-1, 0, 1, 2), default=0,
    help="Gurobi Presolve parameter for the persistent theory LP",
  )
  parser.add_argument(
    "--theory-numeric-focus", type=int, choices=(0, 1, 2, 3), default=0,
    help="Gurobi NumericFocus parameter for the persistent theory LP",
  )
  parser.add_argument(
    "--theory-candidate-timeout", type=float, default=0.0,
    help=(
      "per-candidate theory limit in seconds; zero uses the campaign limit"
    ),
  )
  parser.add_argument(
    "--defer-theory-timeouts", action="store_true",
    help=(
      "temporarily block timed-out complete assignments and continue looking "
      "for a verified leaf; deferred exhaustion is never reported as UNSAT"
    ),
  )
  parser.add_argument(
    "--direct-denominator-limit",
    type=int,
    default=64,
    help="maximum rational denominator for direct Gurobi exactification",
  )
  parser.add_argument("--checkpoint", type=Path)
  parser.add_argument(
    "--clause-source", type=Path, action="append", default=[]
  )
  parser.add_argument(
    "--theory-row-source", type=Path, action="append", default=[],
    help=(
      "compatible checkpoint whose globally valid energy rows seed the "
      "persistent theory LP; rows may be shared across candidate shortlists"
    ),
  )
  parser.add_argument(
    "--require-clause-source-import",
    action="store_true",
    help=(
      "fail instead of silently continuing when supplied clause sources "
      "contribute no clauses to a new checkpoint"
    ),
  )
  parser.add_argument(
    "--witness-source", type=Path, action="append", default=[]
  )
  parser.add_argument(
    "--affine-checksum-codebook",
    type=Path,
    help=(
      "restrict every semantic fiber to rows satisfying the affine checksum "
      "certificate emitted by search_affine_checksum_codebook.py"
    ),
  )
  parser.add_argument(
    "--checkpoint-every",
    type=int,
    default=100,
    help="atomically save every N completed iterations; zero disables it",
  )
  parser.add_argument(
    "--precompute-pair-cycles",
    action="store_true",
    help="compile every cancelling pair of invalid two-cycle trades first",
  )
  parser.add_argument(
    "--precompute-subcubes",
    action="store_true",
    help="compile every disjoint-direction three-cube parity trade first",
  )
  parser.add_argument(
    "--no-dynamic-subcube",
    action="store_true",
    help=(
      "skip the per-candidate subcube recognizer after any requested "
      "precomputation and proceed directly to the theory oracle"
    ),
  )
  parser.add_argument(
    "--no-dynamic-cycle",
    action="store_true",
    help=(
      "skip the per-candidate length-two/three cycle recognizer and let the "
      "exact theory oracle separate any remaining cycle obstruction"
    ),
  )
  parser.add_argument(
    "--no-balanced-coordinate-flip",
    action="store_true",
    help="disable exact balanced coordinate-flip trades",
  )
  parser.add_argument(
    "--balanced-flip-half-sizes",
    type=int,
    nargs="+",
    default=(3, 4, 5),
    help="balanced coordinate-flip half-sizes tried in increasing order",
  )
  parser.add_argument(
    "--balanced-flip-largest-cadence",
    type=int,
    default=1,
    metavar="N",
    help=(
      "scan the largest configured half-size only every Nth candidate; "
      "smaller configured sizes are still scanned every time"
    ),
  )
  parser.add_argument(
    "--structural-clause-batch",
    type=int,
    default=1,
    help="learn up to this many violated balanced-flip clauses per master row",
  )
  parser.add_argument(
    "--no-shrink-farkas",
    action="store_true",
    help="learn the full Farkas support to trade clause strength for speed",
  )
  parser.add_argument(
    "--shrink-farkas-every",
    type=int,
    default=1,
    metavar="N",
    help=(
      "deletion-shrink every Nth Farkas clause and learn full supports "
      "between them; default 1 shrinks every clause"
    ),
  )
  args = parser.parse_args()
  if args.checkpoint_every < 0:
    raise ValueError("checkpoint interval must be nonnegative")
  if args.sat_rebuild_every < 0:
    raise ValueError("SAT rebuild interval must be nonnegative")
  if args.shrink_farkas_every < 1:
    raise ValueError("Farkas shrink interval must be positive")
  if args.threads < 1:
    raise ValueError("threads must be positive")
  if args.soft_memory_limit_gb <= 0:
    raise ValueError("soft memory limit must be positive")
  if args.direct_denominator_limit < 1:
    raise ValueError("direct denominator limit must be positive")
  if args.candidate_top_k < 1:
    raise ValueError("candidate top-k must be positive")
  if not args.balanced_flip_half_sizes or any(
      size < 1 for size in args.balanced_flip_half_sizes
  ):
    raise ValueError("balanced-flip half-sizes must be positive")
  if args.balanced_flip_largest_cadence < 1:
    raise ValueError("balanced-flip largest cadence must be positive")
  if args.structural_clause_batch < 1:
    raise ValueError("structural-clause batch must be positive")
  if args.source_moduli and args.auxiliary_bits:
    raise ValueError(
      "catalog-ensemble restriction currently supports zero auxiliaries"
    )
  if args.source_moduli and args.candidate_groups_file:
    raise ValueError(
      "use either --source-moduli or --candidate-groups-file"
    )

  problem = ExistentialModularMultiplicationProblem(
    args.modulus,
    args.target,
    args.left_basis,
    args.right_basis or args.left_basis,
  )
  coordinate_symmetries = (
    (operand_swap_permutation(problem, args.auxiliary_bits),)
    if args.operand_swap_symmetry else ()
  )
  all_semantic_groups = problem.semantic_groups()
  if args.semantic_lefts and args.semantic_pairs:
    raise ValueError("use either semantic lefts or semantic pairs, not both")
  if args.semantic_pairs:
    active_pairs = tuple(sorted({
      tuple(int(value) % args.modulus for value in item.split(":", 1))
      for item in args.semantic_pairs.split(",") if item
    }))
    unknown_pairs = set(active_pairs) - set(all_semantic_groups)
    if unknown_pairs:
      raise ValueError(f"unknown semantic pairs: {sorted(unknown_pairs)}")
    active_lefts = None
    active_semantics = active_pairs
  elif args.semantic_lefts:
    active_pairs = None
    active_lefts = tuple(sorted({
      int(value) % args.modulus
      for value in args.semantic_lefts.split(",") if value
    }))
    active_semantics = tuple(
      semantic for semantic in sorted(all_semantic_groups)
      if semantic[0] in active_lefts
    )
    if not active_semantics:
      raise ValueError("semantic-left selection contains no valid fibers")
  else:
    active_pairs = None
    active_lefts = None
    active_semantics = tuple(sorted(all_semantic_groups))
  partial_core = len(active_semantics) < len(all_semantic_groups)
  candidate_groups = None
  preferred_codebook = None
  affine_checksum = None
  if args.source_moduli:
    source_moduli = tuple(
      int(value) for value in args.source_moduli.split(",") if value
    )
    if not source_moduli:
      raise ValueError("source moduli cannot be empty")
    cache = load_modular_cache()
    sources = tuple(
      cache[(modulus, args.source_target % modulus, False)]
      for modulus in source_moduli
    )
    if any(
        int(source[0]) + int(source[1]) != problem.n or source[7]
        for source in sources
    ):
      raise ValueError(
        "sources and target must have equal original width and zero auxiliaries"
      )
    source_coefficients = tuple(tuple(source[6]) for source in sources)
    candidate_groups = {}
    preferred_codebook = {}
    for semantic, rows in sorted(problem.semantic_groups().items()):
      rank_sum = {row: 0.0 for row in rows}
      source_minima = []
      for coefficients in source_coefficients:
        ordered = sorted(rows, key=lambda row: (
          qubo_energy(coefficients, row, ()),
          sum(row),
          row,
        ))
        source_minima.append(ordered[0])
        denominator = max(1, len(ordered) - 1)
        for rank, row in enumerate(ordered):
          rank_sum[row] += rank / denominator
      ranked = sorted(rows, key=lambda row: (
        rank_sum[row] / len(source_coefficients),
        sum(row),
        row,
      ))
      candidate_groups[semantic] = tuple(dict.fromkeys(
        (*source_minima, *ranked[:args.candidate_top_k])
      ))
      preferred_codebook[semantic] = source_minima[0]
    if partial_core:
      candidate_groups = {
        semantic: candidate_groups[semantic]
        for semantic in active_semantics
      }
      preferred_codebook = {
        semantic: preferred_codebook[semantic]
        for semantic in active_semantics
      }
  if args.candidate_groups_file:
    payload = json.loads(
      args.candidate_groups_file.read_text(encoding="utf-8")
    )
    identity = (
      int(payload.get("modulus", -1)),
      int(payload.get("target", -1)),
      tuple(map(int, payload.get("left_basis", ()))),
      tuple(map(int, payload.get("right_basis", ()))),
    )
    expected_identity = (
      problem.modulus, problem.target,
      problem.left_basis, problem.right_basis,
    )
    if identity != expected_identity:
      raise ValueError("candidate-group file is incompatible")
    raw_groups = {
      tuple(map(int, item["semantic"])): tuple(
        tuple(map(int, row)) for row in item["rows"]
      )
      for item in payload.get("candidate_groups", ())
    }
    if set(raw_groups) != set(all_semantic_groups):
      raise ValueError(
        "candidate-group file must name every semantic fiber exactly once"
      )
    candidate_groups = {
      semantic: raw_groups[semantic] for semantic in active_semantics
    }
    preferred_codebook = {
      semantic: candidate_groups[semantic][0]
      for semantic in active_semantics
    }
  if args.affine_checksum_codebook is not None:
    payload = json.loads(
      args.affine_checksum_codebook.read_text(encoding="utf-8")
    )
    identity = (
      int(payload.get("modulus", -1)),
      int(payload.get("target", -1)),
      tuple(map(int, payload.get("left_basis", ()))),
      tuple(map(int, payload.get("right_basis", ()))),
      int(payload.get("auxiliary_bits", -1)),
    )
    expected_identity = (
      problem.modulus,
      problem.target,
      problem.left_basis,
      problem.right_basis,
      args.auxiliary_bits,
    )
    if identity != expected_identity or payload.get("status") != "sat":
      raise ValueError("affine-checksum certificate is incompatible")
    checksum = payload.get("checksum") or {}
    prime = int(checksum["prime"])
    constant = int(checksum["constant"])
    checksum_coefficients = tuple(map(int, checksum["coefficients"]))
    if (
        len(checksum_coefficients) != problem.n
        or prime < 2
        or any(value % prime == 0 for value in checksum_coefficients)
    ):
      raise ValueError("affine-checksum certificate is malformed")
    affine_checksum = {
      "prime": prime,
      "constant": constant,
      "coefficients": list(checksum_coefficients),
    }
    witness_rows = {
      tuple(map(int, witness["semantic"])):
      tuple(map(int, witness["original"]))
      for witness in payload.get("zero_witnesses", ())
    }
    restricted = {}
    preferred = {}
    for semantic in active_semantics:
      rows = (
        all_semantic_groups[semantic]
        if candidate_groups is None else candidate_groups[semantic]
      )
      retained = tuple(
        row for row in rows
        if sum(
          coefficient * bit
          for coefficient, bit in zip(checksum_coefficients, row)
        ) % prime == constant
      )
      if not retained:
        raise ValueError(
          f"affine checksum leaves semantic fiber {semantic} empty"
        )
      restricted[semantic] = retained
      preferred_row = witness_rows.get(semantic)
      preferred[semantic] = (
        preferred_row if preferred_row in retained else retained[0]
      )
    candidate_groups = restricted
    preferred_codebook = preferred
  clauses: list[tuple[int, ...]] = []
  clause_kinds: list[str] = []
  saved_theory_global_rows: tuple[int, ...] = ()
  deferred_candidates: list[tuple[int, ...]] = []
  completed = 0
  if args.checkpoint and args.checkpoint.exists():
    saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    expected = (
      problem.modulus,
      problem.target,
      list(problem.left_basis),
      list(problem.right_basis),
      args.auxiliary_bits,
    )
    actual = (
      saved["modulus"], saved["target"],
      saved["left_basis"], saved["right_basis"],
      int(saved.get("auxiliary_bits", 0)),
    )
    if actual != expected:
      raise ValueError("checkpoint does not match the requested problem")
    saved_lefts = saved.get("active_lefts")
    if saved_lefts is not None:
      saved_lefts = tuple(map(int, saved_lefts))
    if saved_lefts != active_lefts:
      raise ValueError("checkpoint does not match the active semantic core")
    saved_pairs = saved.get("active_pairs")
    if saved_pairs is not None:
      saved_pairs = tuple(tuple(map(int, pair)) for pair in saved_pairs)
    if saved_pairs != active_pairs:
      raise ValueError("checkpoint does not match the active semantic pairs")
    if bool(saved.get("operand_swap_symmetry", False)) != bool(
        args.operand_swap_symmetry
    ):
      raise ValueError("checkpoint does not match operand-swap symmetry")
    if saved.get("affine_checksum") != affine_checksum:
      raise ValueError("checkpoint does not match affine checksum")
    clauses = [tuple(clause) for clause in saved.get("clauses", ())]
    clause_kinds = list(map(str, saved.get(
      "clause_kinds", ("legacy_unknown",) * len(clauses)
    )))
    if len(clause_kinds) != len(clauses):
      raise ValueError("checkpoint clause kinds are not aligned with clauses")
    completed = int(saved.get("iterations", 0))
    saved_theory_global_rows = tuple(map(
      int, saved.get("theory_global_rows", ()),
    ))
    deferred_candidates = [
      tuple(map(int, clause))
      for clause in saved.get("deferred_candidate_clauses", ())
    ]

  preferred_lifted = {}
  for source_path in args.witness_source:
    source = json.loads(source_path.read_text(encoding="utf-8"))
    source_identity = (
      source.get("modulus"), source.get("target"),
      tuple(source.get("left_basis", ())),
      tuple(source.get("right_basis", ())),
      int(source.get("auxiliary_bits", 0)),
    )
    expected_source = (
      problem.modulus, problem.target,
      problem.left_basis, problem.right_basis, args.auxiliary_bits,
    )
    if source_identity != expected_source:
      raise ValueError(f"incompatible witness source {source_path}")
    for witness in source.get("zero_witnesses", ()):
      semantic = tuple(map(int, witness["semantic"]))
      if semantic in active_semantics:
        preferred_lifted[semantic] = (
          tuple(map(int, witness["original"])),
          tuple(map(int, witness["auxiliary"])),
        )

  imported_theory_rows: set[int] = set(saved_theory_global_rows)
  for source_path in args.theory_row_source:
    source = json.loads(source_path.read_text(encoding="utf-8"))
    source_identity = (
      source.get("modulus"), source.get("target"),
      tuple(source.get("left_basis", ())),
      tuple(source.get("right_basis", ())),
      int(source.get("auxiliary_bits", 0)),
    )
    expected_source = (
      problem.modulus, problem.target,
      problem.left_basis, problem.right_basis, args.auxiliary_bits,
    )
    if source_identity != expected_source:
      raise ValueError(f"incompatible theory-row source {source_path}")
    imported_theory_rows.update(map(
      int, source.get("theory_global_rows", ()),
    ))
  if args.theory_row_source:
    print(json.dumps({
      "theory_row_source_files": len(args.theory_row_source),
      "imported_theory_rows": len(imported_theory_rows),
    }), flush=True)

  solver = CodebookCegar(
    problem,
    clauses,
    auxiliary_bits=args.auxiliary_bits,
    seed=args.seed,
    active_semantics=active_semantics,
    coordinate_symmetry_permutations=coordinate_symmetries,
    candidate_groups=candidate_groups,
    preferred_codebook=(None if preferred_lifted else preferred_codebook),
    preferred_lifted_codebook=(
      preferred_lifted if preferred_lifted else None
    ),
  )
  imported_clause_count = 0
  if args.checkpoint and not args.checkpoint.exists():
    existing = set(solver.clauses)
    for source_path in args.clause_source:
      source = json.loads(source_path.read_text(encoding="utf-8"))
      if source.get("operand_swap_symmetry", False) and not (
          args.operand_swap_symmetry
      ):
        raise ValueError(
          "cannot import symmetry-restricted clauses into an unrestricted "
          f"search: {source_path}"
        )
      source_identity = (
        source.get("modulus"), source.get("target"),
        tuple(source.get("left_basis", ())),
        tuple(source.get("right_basis", ())),
        int(source.get("auxiliary_bits", 0)),
      )
      expected_source = (
        problem.modulus, problem.target,
        problem.left_basis, problem.right_basis, args.auxiliary_bits,
      )
      if source_identity != expected_source:
        raise ValueError(f"incompatible clause source {source_path}")
      for raw_clause in source.get("clauses", ()):
        clause = tuple(map(int, raw_clause))
        if (
            clause
            and clause not in existing
            and all(row in solver.selector_for_row for row in clause)
        ):
          solver.clauses.append(clause)
          clause_kinds.append("imported")
          existing.add(clause)
          imported_clause_count += 1
  if args.clause_source:
    print(json.dumps({
      "clause_source_files": len(args.clause_source),
      "imported_clauses": imported_clause_count,
    }), flush=True)
    if args.require_clause_source_import and imported_clause_count == 0:
      raise ValueError(
        "clause sources contributed no compatible clauses; refusing a "
        "silent cold start"
      )
  if args.precompute_pair_cycles:
    if args.auxiliary_bits:
      raise ValueError("pair-cycle precomputation currently supports m=0")
    added = solver.add_all_disjoint_two_cycle_clauses()
    clause_kinds.extend(("precomputed_two_cycle",) * added)
    print(json.dumps({
      "precomputed_pair_cycle_clauses": added,
      "clauses": len(solver.clauses),
    }), flush=True)
  if args.precompute_subcubes:
    if args.auxiliary_bits:
      raise ValueError("subcube precomputation currently supports m=0")
    added = solver.add_all_disjoint_subcube_clauses()
    clause_kinds.extend(("precomputed_subcube",) * added)
    print(json.dumps({
      "precomputed_subcube_clauses": added,
      "clauses": len(solver.clauses),
    }), flush=True)
  master = (
    IncrementalSatCodebookMaster(
      solver, solver.clauses, backend=args.sat_backend
    )
    if args.master == "sat" else None
  )
  if deferred_candidates:
    if not args.defer_theory_timeouts or master is None:
      deferred_candidates = []
    else:
      for clause in deferred_candidates:
        master.add_nogood(clause)
  theory = (
    PersistentGurobiCodebookTheory(
      solver,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      coefficient_bound=args.theory_coefficient_bound,
      constraint_generation_batch=args.theory_cut_batch,
      coefficient_objective=args.theory_coefficient_objective,
      method=args.theory_method,
      presolve=args.theory_presolve,
      numeric_focus=args.theory_numeric_focus,
      initial_global_rows=tuple(sorted(imported_theory_rows)),
      fill_cut_batch=args.theory_fill_cut_batch,
    )
    if args.theory_backend == "gurobi" else None
  )
  loop_started = time.monotonic()
  deadline = time.monotonic() + args.timeout if args.timeout else None
  status = "unknown"
  coefficients: tuple[float, ...] = ()
  symmetry_reduced_coefficients: tuple[float, ...] = ()
  closure = {}
  last_master_seconds = None
  last_structural_scan_seconds = None
  last_theory_seconds = None

  def clause_statistics() -> dict[str, object]:
    counts = dict(sorted(Counter(clause_kinds).items()))
    structural = sum(
      count for kind, count in counts.items()
      if kind in {
        "cycle", "subcube", "precomputed_two_cycle",
        "precomputed_subcube",
      } or kind.startswith("balanced_coordinate_flip_h")
    )
    farkas = counts.get("farkas", 0)
    return {
      "clause_kinds": clause_kinds,
      "clause_kind_counts": counts,
      "imported_clause_count": imported_clause_count,
      "structural_clauses": structural,
      "farkas_clauses": farkas,
      "structural_fraction_of_learned": (
        structural / (structural + farkas)
        if structural + farkas else None
      ),
    }

  def save_periodically(iteration: int) -> None:
    if (
      args.checkpoint
      and args.checkpoint_every
      and iteration % args.checkpoint_every == 0
    ):
      save_checkpoint(
        args.checkpoint,
        problem,
        solver,
        iteration,
        "unknown",
        extra={
          "active_lefts": active_lefts,
          "active_pairs": active_pairs,
          "active_semantic_count": len(active_semantics),
          "operand_swap_symmetry": args.operand_swap_symmetry,
          "affine_checksum": affine_checksum,
          "balanced_coordinate_flip_enabled": (
            not args.no_balanced_coordinate_flip
          ),
          "balanced_flip_half_sizes": list(args.balanced_flip_half_sizes),
          "balanced_flip_largest_cadence": (
            args.balanced_flip_largest_cadence
          ),
          "structural_clause_batch": args.structural_clause_batch,
          "theory_global_rows": (
            sorted(theory.global_rows) if theory is not None else []
          ),
          "imported_theory_row_count": len(imported_theory_rows),
          "deferred_candidate_clauses": deferred_candidates,
          **clause_statistics(),
        },
      )

  def defer_selected_candidate(
      selected: tuple[int, ...],
      iteration: int,
      iteration_started: float,
      theory_started: float,
      reason: str,
  ) -> None:
    nonlocal last_theory_seconds
    if master is None:
      raise RuntimeError("candidate deferral requires the SAT master")
    deferred = tuple(
      selected[group]
      for group in range(len(selected))
      if len(solver.rows_by_group[group]) > 1
    )
    master.add_nogood(deferred)
    deferred_candidates.append(deferred)
    last_theory_seconds = time.monotonic() - theory_started
    print(json.dumps({
      "iteration": iteration,
      "theory_deferred": True,
      "defer_reason": reason,
      "deferred_clause": len(deferred),
      "deferred_candidates": len(deferred_candidates),
      "clauses": len(solver.clauses),
      "master_seconds": last_master_seconds,
      "theory_seconds": last_theory_seconds,
      "iteration_seconds": time.monotonic() - iteration_started,
      "loop_elapsed_seconds": time.monotonic() - loop_started,
    }), flush=True)
    save_periodically(iteration)

  for offset in range(args.iterations):
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
      status = "timeout"
      completed += offset
      break
    iteration_started = time.monotonic()
    master_started = time.monotonic()
    if (
        master is not None
        and args.sat_rebuild_every
        and completed + offset > 0
        and (completed + offset) % args.sat_rebuild_every == 0
    ):
      master.delete()
      master = IncrementalSatCodebookMaster(
        solver, solver.clauses, backend=args.sat_backend
      )
      if args.defer_theory_timeouts:
        for clause in deferred_candidates:
          master.add_nogood(clause)
    try:
      if (
          completed + offset == 0
          and len(solver.preferred_rows) == len(solver.groups)
      ):
        # Test the coherent catalog-source codebook before letting the SAT
        # master perturb it.  Phase preferences are not assumptions: CDCL is
        # free to return another satisfying one-hot assignment, which used to
        # discard the strongest ensemble warm start on the very first round.
        selected = tuple(
          solver.preferred_rows[group]
          for group in range(len(solver.groups))
        )
      else:
        selected = (
          master.solve()
          if master is not None else
          solver.solve_master_csp(completed + offset, remaining)
          if args.master == "csp" else
          solver.solve_master(completed + offset, remaining)
        )
    except TimeoutError:
      status = "timeout"
      completed += offset
      break
    last_master_seconds = time.monotonic() - master_started
    if selected is None:
      if deferred_candidates:
        status = "deferred_exhausted"
      else:
        status = "core_unsat" if partial_core else "unsat"
      completed += offset
      break
    codebook = {
      solver.groups[group][0]: solver.lifted[row][0]
      for group, row in enumerate(selected)
    }
    structural_scan_started = time.monotonic()
    scheduled_half_sizes = scheduled_balanced_half_sizes(
      args.balanced_flip_half_sizes,
      args.balanced_flip_largest_cadence,
      completed + offset + 1,
    )
    scanned_half_sizes: tuple[int, ...] = ()
    trades: list[tuple[object, str]] = []
    cycle = (
      find_disjoint_cycle_trade(problem, codebook)
      if (
        args.auxiliary_bits == 0
        and not partial_core
        and not args.no_dynamic_cycle
      ) else None
    )
    if cycle is not None:
      trades.append((cycle, "cycle"))
    elif (
        args.auxiliary_bits == 0
        and not args.no_balanced_coordinate_flip
        and not (
          affine_checksum is not None
          and all(
            size % int(affine_checksum["prime"]) != 0
            for size in scheduled_half_sizes
          )
        )
    ):
      scanned_half_sizes = scheduled_half_sizes
      for trade in find_balanced_coordinate_flip_trades(
          problem,
          codebook,
          half_sizes=scanned_half_sizes,
          require_complete=False,
          maximum=args.structural_clause_batch,
      ):
        trades.append((
          trade,
          f"balanced_coordinate_flip_h{len(trade.zero_rows) // 2}",
        ))
    if not trades and not args.no_dynamic_subcube:
      subcube = (
        find_disjoint_subcube_trade(problem, codebook)
        if args.auxiliary_bits == 0 and not partial_core else None
      )
      if subcube is not None:
        trades.append((subcube, "subcube"))
    last_structural_scan_seconds = (
      time.monotonic() - structural_scan_started
    )
    if trades:
      existing_clauses = set(solver.clauses)
      learned = []
      for trade, trade_kind in trades:
        trade_groups = tuple(sorted({
          solver.group_for_row[solver.row_for_lifted[(row, ())]]
          for row in trade.zero_rows
        }))
        clause = tuple(
          selected[group]
          for group in trade_groups
          if len(solver.rows_by_group[group]) > 1
        )
        if clause in existing_clauses:
          continue
        existing_clauses.add(clause)
        solver.clauses.append(clause)
        clause_kinds.append(trade_kind)
        if master is not None:
          master.add_nogood(clause)
        learned.append((trade_kind, len(trade_groups), len(clause)))
      if not learned:
        raise RuntimeError("structural recognizer returned only known clauses")
      print(json.dumps({
        "iteration": completed + offset + 1,
        "structural_batch": len(learned),
        "trades": [kind for kind, _core, _clause in learned],
        "cores": [core for _kind, core, _clause in learned],
        "clause_sizes": [clause for _kind, _core, clause in learned],
        "clauses": len(solver.clauses),
        "scanned_half_sizes": list(scanned_half_sizes),
        "master_seconds": last_master_seconds,
        "structural_scan_seconds": last_structural_scan_seconds,
        "iteration_seconds": time.monotonic() - iteration_started,
        "loop_elapsed_seconds": time.monotonic() - loop_started,
      }), flush=True)
      save_periodically(completed + offset + 1)
      continue
    theory_started = time.monotonic()
    candidate_deadline = (
      theory_started + args.theory_candidate_timeout
      if args.theory_candidate_timeout > 0 else None
    )
    theory_candidate_coefficients: tuple[float, ...] | None = None
    if theory is None:
      support = solver.farkas_support(selected)
    else:
      theory_remaining = remaining
      if args.theory_candidate_timeout > 0:
        theory_remaining = (
          args.theory_candidate_timeout
          if theory_remaining is None else
          min(theory_remaining, args.theory_candidate_timeout)
        )
      theory_status, theory_result = theory.check(selected, theory_remaining)
      if theory_status == "timeout":
        if args.defer_theory_timeouts and master is not None:
          defer_selected_candidate(
            selected, completed + offset + 1,
            iteration_started, theory_started, "gurobi_timeout",
          )
          continue
        status = "timeout"
        completed += offset
        break
      if theory_status == "numerical":
        if args.defer_theory_timeouts and candidate_deadline is not None:
          defer_selected_candidate(
            selected, completed + offset + 1,
            iteration_started, theory_started, "gurobi_numerical",
          )
          continue
        support = solver.farkas_support(selected)
      elif theory_status == "sat":
        support = None
        theory_candidate_coefficients = tuple(map(float, theory_result))
      else:
        support = tuple(theory_result)
        # A floating dual support becomes a Boolean clause only after the
        # exact-rational oracle confirms that partial codebook infeasible.
        trial = tuple(selected[group] for group in support)
        confirmation_remaining = (
          None if candidate_deadline is None else
          max(0.001, candidate_deadline - time.monotonic())
        )
        confirmation = (
          solver.primal_on_global_rows(
            trial, theory.global_rows, confirmation_remaining,
          )
          if theory.constraint_generation_batch else
          solver.primal(trial, confirmation_remaining)
        )
        if not support or confirmation.status != 2:
          if args.defer_theory_timeouts and candidate_deadline is not None:
            defer_selected_candidate(
              selected, completed + offset + 1,
              iteration_started, theory_started,
              "confirmation_timeout"
              if confirmation.status == 1 else "unconfirmed_support",
            )
            continue
          support = solver.farkas_support(selected)
    last_theory_seconds = time.monotonic() - theory_started
    if support is None:
      verified = False
      message = "no directly reconstructed Gurobi candidate"
      closure = {}
      if theory_candidate_coefficients is not None:
        print(json.dumps({
          "iteration": completed + offset + 1,
          "candidate_separator": True,
          "raw_max_abs_coefficient": max(
            map(abs, theory_candidate_coefficients), default=0.0
          ),
          "theory_global_rows": (
            len(theory.global_rows) if theory is not None else None
          ),
          "theory_seconds": last_theory_seconds,
        }), flush=True)
        symmetry_reduced_coefficients = _primitive_integer_coefficients(
          theory_candidate_coefficients,
          denominator_limit=args.direct_denominator_limit,
        )
        verified, message, closure = solver.verify_active_qubo(
          symmetry_reduced_coefficients
        )
        print(json.dumps({
          "iteration": completed + offset + 1,
          "direct_integer_verified": verified,
          "verify_message": message,
          "direct_max_abs_coefficient": max(
            map(abs, symmetry_reduced_coefficients), default=0
          ),
        }), flush=True)
      if not verified:
        primal = solver.primal(selected)
        if primal.status != 0:
          raise RuntimeError(primal.message)
        symmetry_reduced_coefficients = _primitive_integer_coefficients(primal.x)
        verified, message, closure = solver.verify_active_qubo(
          symmetry_reduced_coefficients
        )
      if not verified:
        raise RuntimeError(message)
      coefficients = tuple(
        int(round(value)) for value in solver.expand_coefficients(
          symmetry_reduced_coefficients
        )
      )
      if len(closure) == len(all_semantic_groups):
        verified, message, _witnesses = (
          verify_existential_modular_multiplication_qubo(
            problem, coefficients, args.auxiliary_bits
          )
        )
        if not verified:
          raise RuntimeError(message)
        status = "sat"
      else:
        status = "core_sat"
      completed += offset + 1
      break
    shrink_this_clause = (
      not args.no_shrink_farkas
      and (completed + offset + 1) % args.shrink_farkas_every == 0
    )
    if not shrink_this_clause:
      core = support
    elif theory is None:
      core = solver.shrink_core(selected, support)
    else:
      core = theory.shrink_support(selected, support, remaining)
      exact_rows = tuple(selected[group] for group in core)
      confirmation = (
        solver.primal_on_global_rows(exact_rows, theory.global_rows)
        if theory.constraint_generation_batch else solver.primal(exact_rows)
      )
      if confirmation.status != 2:
        core = solver.shrink_core(selected, support)
    clause = tuple(
      selected[group]
      for group in core if len(solver.rows_by_group[group]) > 1
    )
    solver.clauses.append(clause)
    clause_kinds.append("farkas")
    if master is not None:
      master.add_nogood(clause)
    print(json.dumps({
      "iteration": completed + offset + 1,
      "farkas_support": len(support),
      "core": len(core),
      "clause": len(clause),
      "clauses": len(solver.clauses),
      "scanned_half_sizes": list(scanned_half_sizes),
      "master_seconds": last_master_seconds,
      "structural_scan_seconds": last_structural_scan_seconds,
      "theory_seconds": last_theory_seconds,
      "iteration_seconds": time.monotonic() - iteration_started,
      "loop_elapsed_seconds": time.monotonic() - loop_started,
    }), flush=True)
    save_periodically(completed + offset + 1)
  else:
    completed += args.iterations

  if args.checkpoint:
    save_checkpoint(
      args.checkpoint,
      problem,
      solver,
      completed,
      status,
      coefficients,
      extra={
        "active_lefts": active_lefts,
        "active_pairs": active_pairs,
        "active_semantic_count": len(active_semantics),
        "operand_swap_symmetry": args.operand_swap_symmetry,
        "affine_checksum": affine_checksum,
        "balanced_coordinate_flip_enabled": (
          not args.no_balanced_coordinate_flip
        ),
        "balanced_flip_half_sizes": list(args.balanced_flip_half_sizes),
        "balanced_flip_largest_cadence": (
          args.balanced_flip_largest_cadence
        ),
        "structural_clause_batch": args.structural_clause_batch,
        "theory_global_rows": (
          sorted(theory.global_rows) if theory is not None else []
        ),
        "imported_theory_row_count": len(imported_theory_rows),
        "deferred_candidate_clauses": deferred_candidates,
        "configured_timeout_seconds": args.timeout,
        "elapsed_seconds": time.monotonic() - started,
        "loop_seconds": time.monotonic() - loop_started,
        "last_master_seconds": last_master_seconds,
        "last_structural_scan_seconds": last_structural_scan_seconds,
        "last_theory_seconds": last_theory_seconds,
        "symmetry_reduced_coefficients": (
          symmetry_reduced_coefficients
          if args.operand_swap_symmetry else ()
        ),
        "closure_size": len(closure),
        "closure_semantics": [list(semantic) for semantic in sorted(closure)],
        "zero_witnesses": [
          {
            "semantic": list(semantic),
            "original": list(original),
            "auxiliary": list(auxiliary),
          }
          for semantic, (original, auxiliary) in sorted(closure.items())
        ],
        "complete_semantics": status == "sat",
        **clause_statistics(),
      },
    )
  if master is not None:
    master.delete()
  if theory is not None:
    theory.delete()
  print(json.dumps({
    "status": status,
    "iterations": completed,
    "clauses": len(solver.clauses),
    "coefficients": coefficients,
    "active_fibers": len(active_semantics),
    "closure_fibers": len(closure),
    "balanced_coordinate_flip_enabled": (
      not args.no_balanced_coordinate_flip
    ),
    "balanced_flip_half_sizes": list(args.balanced_flip_half_sizes),
    "balanced_flip_largest_cadence": args.balanced_flip_largest_cadence,
    "structural_clause_batch": args.structural_clause_batch,
    "elapsed_seconds": time.monotonic() - started,
    "loop_seconds": time.monotonic() - loop_started,
    "last_master_seconds": last_master_seconds,
    "last_structural_scan_seconds": last_structural_scan_seconds,
    "last_theory_seconds": last_theory_seconds,
    **clause_statistics(),
  }), flush=True)


if __name__ == "__main__":
  main()
