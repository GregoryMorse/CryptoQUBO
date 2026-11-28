#!/usr/bin/env python3
"""Search complement-invariant fixed-prime modular multiplication QUBOs.

The recovered target-one certificates at primes 23, 37, and 41 share an exact
structure.  Each operand radix sums to the prime, selected witnesses occur in
simultaneous-complement pairs, and the QUBO is invariant under complementing
all variables.  In spin coordinates this is a zero-field Ising model

    C + sum(J[i,j] * s[i] * s[j]).

This script searches that table-derived family.  It quotients semantic inverse
pairs by ``(a, a^-1) ~ (-a, -a^-1)``, uses a dependency-free finite-domain
nogood master, and learns exact rational Farkas conflicts in the reduced spin
moment space.
"""

from __future__ import annotations

import argparse
from array import array
from collections import defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import random
import sys
import time
from types import SimpleNamespace
from typing import Sequence

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import bmat, coo_array, csr_array

from sat_qubo.modular_qubo import (
  ExistentialModularMultiplicationProblem,
  direct_codebook_modular_multiplication_qubo,
  find_balanced_coordinate_flip_trade,
  find_disjoint_cycle_trade,
  find_disjoint_subcube_trade,
  qubo_energy,
  synthesize_existential_modular_multiplication_qubo_scipy,
  verify_existential_modular_multiplication_qubo,
)
from sat_qubo.modular_cache import load_modular_cache


def parse_basis(text: str) -> tuple[int, ...]:
  basis = tuple(int(value) for value in text.split(",") if value)
  if not basis:
    raise argparse.ArgumentTypeError("a basis cannot be empty")
  return basis


def _spin_features(bits: Sequence[int | bool]) -> tuple[int, ...]:
  spins = tuple(2 * int(bit) - 1 for bit in bits)
  return tuple(
    spins[first] * spins[second]
    for first in range(len(spins))
    for second in range(first + 1, len(spins))
  ) + (1,)


def _fraction(value: Fraction) -> list[int]:
  return [value.numerator, value.denominator]


def _integerize(values: Sequence[float]) -> tuple[int, ...]:
  """Rationally reconstruct and primitively scale an LP vertex."""
  fractions = tuple(
    Fraction(float(value)).limit_denominator(1_000_000)
    for value in values
  )
  denominator = math.lcm(*(value.denominator for value in fractions))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in fractions
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  if divisor > 1:
    integers = tuple(value // divisor for value in integers)
  return integers


def _spin_couplings_to_boolean_qubo(
    couplings: Sequence[float],
    variables: int,
) -> tuple[float, ...]:
  """Convert ``1 + sum J_ij s_i s_j`` to standard Boolean QUBO order."""
  expected = variables * (variables - 1) // 2
  if len(couplings) != expected:
    raise ValueError(f"expected {expected} zero-field spin couplings")
  linear = [0.0] * variables
  quadratic = []
  constant = 1.0
  position = 0
  for first in range(variables):
    for second in range(first + 1, variables):
      coupling = float(couplings[position])
      position += 1
      constant += coupling
      linear[first] -= 2.0 * coupling
      linear[second] -= 2.0 * coupling
      quadratic.append(4.0 * coupling)
  return tuple((*linear, *quadratic, constant))


class ComplementInvariantCegar:
  """Representative CEGAR in the simultaneous-complement quotient."""

  def __init__(
      self,
      modulus: int,
      left_basis: Sequence[int],
      right_basis: Sequence[int],
      clauses: Sequence[Sequence[int]] = (),
      *,
      target: int = 1,
      seed: int = 0,
      materialize_features: bool = True,
      quotient_features: bool = False,
      dense_features: bool = False,
  ) -> None:
    self.problem = ExistentialModularMultiplicationProblem(
      modulus, target, tuple(left_basis), tuple(right_basis)
    )
    if len(left_basis) != len(right_basis):
      raise ValueError("both complement radices must have equal width")
    if sum(left_basis) % modulus or sum(right_basis) % modulus:
      raise ValueError(
        "each complement radix sum must be zero modulo the modulus"
      )
    self.modulus = modulus
    self.target = target % modulus
    self.width = len(left_basis)
    self.seed = seed
    self.quotient_features = quotient_features
    if materialize_features:
      # Build the exhaustive truth table in packed/vectorized form.  The old
      # tuple-of-Python-int representation used well over a gigabyte by width
      # 18 (modulus 81), before the LP backend allocated anything.  Packed
      # rows plus signed-byte exact features reduce that part of the working
      # set by roughly an order of magnitude.
      full_word_count = 1 << self.problem.n
      word_count = (
        full_word_count // 2 if quotient_features else full_word_count
      )
      words = np.arange(word_count, dtype=np.uint64)
      shifts = np.arange(
        self.problem.n - 1, -1, -1, dtype=np.uint64
      )
      row_matrix = (
        (words[:, np.newaxis] >> shifts[np.newaxis, :]) & 1
      ).astype(np.int8)
      self.rows = tuple(row.tobytes() for row in row_matrix)
      spins = 2 * row_matrix - 1
      feature_count = self.problem.n * (self.problem.n - 1) // 2 + 1
      integer_feature_matrix = np.empty(
        (word_count, feature_count), dtype=np.int8
      )
      column = 0
      for first in range(self.problem.n):
        for second in range(first + 1, self.problem.n):
          integer_feature_matrix[:, column] = (
            spins[:, first] * spins[:, second]
          )
          column += 1
      integer_feature_matrix[:, -1] = 1
      # Every spin-pair entry is +1 or -1, so CSR is strictly denser than
      # the original matrix.  Wide alternating-LP probes keep the compact
      # int8 matrix and convert only their small active row sets to sparse
      # form.  Other exact/legacy routes retain the historical CSR storage.
      self.features = (
        integer_feature_matrix
        if dense_features
        else csr_array(integer_feature_matrix, dtype=float)
      )
      self.integer_features = tuple(
        array("b", row) for row in integer_feature_matrix
      )
      self.margin = np.asarray([
        0.0 if self.problem.is_valid(row) else 1.0
        for row in self.rows
      ])
    else:
      self.rows = ()
      self.features = None
      self.integer_features = ()
      self.margin = np.asarray(())
    self.quotient_row_count = (
      len(self.rows) if quotient_features else len(self.rows) // 2
    )

    representatives = []
    for basis in (self.problem.left_basis, self.problem.right_basis):
      by_residue: dict[int, list[int]] = defaultdict(list)
      for word in range(1 << self.width):
        residue = sum(
          ((word >> bit) & 1) * weight
          for bit, weight in enumerate(basis)
        ) % modulus
        by_residue[residue].append(word)
      representatives.append(by_residue)

    valid_semantics = {
      (left, right)
      for left in range(modulus)
      for right in range(modulus)
      if left * right % modulus == self.target
    }
    self.group_semantics = tuple(sorted({
      min(
        semantic,
        ((-semantic[0]) % modulus, (-semantic[1]) % modulus),
      )
      for semantic in valid_semantics
    }))
    # Kept as a compatibility view for existing target-one diagnostics.
    self.group_residues = tuple(
      semantic[0] for semantic in self.group_semantics
    )
    self.groups: tuple[tuple[tuple[int, int], ...], ...] = tuple(
      tuple(
        (left_word, right_word)
        for left_word in representatives[0][left]
        for right_word in representatives[1][right]
      )
      for left, right in self.group_semantics
    )
    options = tuple(option for group in self.groups for option in group)
    self.option_for_id = options
    self.id_for_option = {
      option: option_id for option_id, option in enumerate(options)
    }
    self.group_for_option = {
      self.id_for_option[option]: group
      for group, options_in_group in enumerate(self.groups)
      for option in options_in_group
    }
    self.option_features = {
      self.id_for_option[(left, right)]: _spin_features(
        tuple((left >> bit) & 1 for bit in range(self.width))
        + tuple((right >> bit) & 1 for bit in range(self.width))
      )
      for left, right in options
    }
    self.domains = tuple(
      frozenset(self.id_for_option[option] for option in group)
      for group in self.groups
    )
    self.clauses = [tuple(int(option) for option in clause)
                    for clause in clauses]

  def solve_master(
      self, iteration: int = 0, timeout: float | None = None
  ) -> tuple[int, ...] | None:
    deadline = None if timeout is None else time.monotonic() + timeout
    domains = [set(domain) for domain in self.domains]
    nogoods = [tuple(
      (self.group_for_option[option], option) for option in clause
    ) for clause in self.clauses]
    by_group: dict[int, list[int]] = defaultdict(list)
    for clause_index, clause in enumerate(nogoods):
      if not clause:
        return None
      for group, _option in clause:
        by_group[group].append(clause_index)

    def check_timeout() -> None:
      if deadline is not None and time.monotonic() >= deadline:
        raise TimeoutError("complement master timed out")

    def propagate(
        current_domains: list[set[int]],
        assigned: dict[int, int],
        queue: list[int],
    ) -> bool:
      while queue:
        check_timeout()
        changed = queue.pop()
        for clause_index in by_group.get(changed, ()):
          remaining = []
          safe = False
          for group, option in nogoods[clause_index]:
            if group in assigned:
              if assigned[group] != option:
                safe = True
                break
            elif option not in current_domains[group]:
              safe = True
              break
            else:
              remaining.append((group, option))
          if safe or len(remaining) > 1:
            continue
          if not remaining:
            return False
          group, option = remaining[0]
          current_domains[group].remove(option)
          if not current_domains[group]:
            return False
          if len(current_domains[group]) == 1 and group not in assigned:
            assigned[group] = next(iter(current_domains[group]))
            queue.append(group)
      return True

    option_activity: dict[int, int] = defaultdict(int)
    for clause in self.clauses:
      for option in clause:
        option_activity[option] += 1
    priority = {
      option: (
        option_activity[option],
        ((option * 0x9E3779B1) ^ (self.seed + iteration)) & 0xFFFFFFFF,
      )
      for option in self.group_for_option
    }

    def search(
        current_domains: list[set[int]],
        assigned: dict[int, int],
    ) -> tuple[int, ...] | None:
      check_timeout()
      if len(assigned) == len(self.groups):
        return tuple(assigned[group] for group in range(len(self.groups)))
      group = min(
        (index for index in range(len(self.groups)) if index not in assigned),
        key=lambda index: (
          len(current_domains[index]), -len(by_group.get(index, ())), index
        ),
      )
      for option in sorted(
          current_domains[group], key=priority.__getitem__
      ):
        next_domains = [set(domain) for domain in current_domains]
        next_domains[group] = {option}
        next_assigned = dict(assigned)
        next_assigned[group] = option
        if not propagate(next_domains, next_assigned, [group]):
          continue
        result = search(next_domains, next_assigned)
        if result is not None:
          return result
      return None

    assigned = {
      group: next(iter(domain))
      for group, domain in enumerate(domains) if len(domain) == 1
    }
    if not propagate(domains, assigned, list(assigned)):
      return None
    return search(domains, assigned)

  def primal(self, selected: Sequence[int]):
    zeros = np.asarray([
      self.option_features[option] for option in selected
    ], dtype=float)
    return linprog(
      np.zeros(self.features.shape[1]),
      A_ub=-self.features,
      b_ub=-self.margin,
      A_eq=zeros,
      b_eq=np.zeros(len(zeros)),
      bounds=(None, None),
      method="highs",
    )

  def bounded_joint_milp(
      self, coefficient_bound: float, timeout: float | None = None
  ):
    """Choose witnesses and zero-field coefficients in one bounded MILP."""
    if coefficient_bound <= 0:
      raise ValueError("coefficient bound must be positive")
    feature_count = self.features.shape[1]
    option_count = len(self.option_for_id)
    variable_count = feature_count + option_count
    big_m = coefficient_bound * feature_count
    row_indices: list[int] = []
    column_indices: list[int] = []
    values: list[float] = []
    lower: list[float] = []
    upper: list[float] = []

    def add(entries, minimum, maximum) -> None:
      row = len(lower)
      for column, value in entries:
        row_indices.append(row)
        column_indices.append(column)
        values.append(float(value))
      lower.append(minimum)
      upper.append(maximum)

    features = self.features.tocsr()
    for row in range(features.shape[0]):
      start, end = features.indptr[row:row + 2]
      add(
        zip(features.indices[start:end], features.data[start:end]),
        self.margin[row],
        np.inf,
      )
    for domain in self.domains:
      add(((feature_count + option, 1.0) for option in domain), 1.0, 1.0)
    for option in range(option_count):
      add(
        (*enumerate(self.option_features[option]),
         (feature_count + option, big_m)),
        -np.inf,
        big_m,
      )
    matrix = coo_array(
      (values, (row_indices, column_indices)),
      shape=(len(lower), variable_count),
    ).tocsc()
    options = {"presolve": True, "mip_rel_gap": 0.0}
    if timeout is not None:
      options["time_limit"] = max(0.0, timeout)
    result = milp(
      np.zeros(variable_count),
      integrality=np.concatenate((
        np.zeros(feature_count), np.ones(option_count)
      )),
      bounds=Bounds(
        np.concatenate((
          np.full(feature_count, -coefficient_bound),
          np.zeros(option_count),
        )),
        np.concatenate((
          np.full(feature_count, coefficient_bound),
          np.ones(option_count),
        )),
      ),
      constraints=LinearConstraint(
        matrix, np.asarray(lower), np.asarray(upper)
      ),
      options=options,
    )
    if result.status == 2:
      return None, result
    if result.x is None:
      raise TimeoutError(result.message)
    selected = tuple(
      max(domain, key=lambda option: result.x[feature_count + option])
      for domain in self.domains
    )
    return selected, result

  def _normalized_joint_gurobi(
      self,
      timeout: float | None = None,
      *,
      selector_formulation: str = "indicator",
      threads: int = 4,
      soft_memory_limit_gb: float = 2.0,
  ):
    """Solve the complete normalized selector model with Gurobi."""
    try:
      import gurobipy as gp
    except ImportError as error:
      raise RuntimeError(
        "the Gurobi joint backend requires the gurobipy package"
      ) from error

    pair_count = self.features.shape[1] - 1
    option_count = len(self.option_for_id)
    half = self.quotient_row_count
    try:
      model = gp.Model("normalized_joint_modular_codebook")
    except gp.GurobiError as error:
      raise RuntimeError(
        "Gurobi could not start with the configured license"
      ) from error
    model.Params.OutputFlag = 0
    model.Params.MIPGap = 0.0
    model.Params.MIPFocus = 1
    model.Params.Symmetry = 2
    model.Params.Seed = self.seed
    model.Params.Threads = threads
    model.Params.NodefileStart = 0.5
    model.Params.SoftMemLimit = soft_memory_limit_gb
    # We need one positive-margin certificate, not a proof of the largest
    # normalized margin.  Stopping at this threshold can save most of the
    # branch-and-bound tail after a usable codebook is found.
    model.Params.BestObjStop = 1e-4
    if timeout is not None:
      model.Params.TimeLimit = max(0.0, timeout)

    continuous = model.addMVar(
      pair_count + 1,
      lb=np.concatenate((np.full(pair_count, -1.0), (0.0,))),
      ub=np.concatenate((np.full(pair_count, 1.0), (2.0,))),
      name="continuous",
    )
    selectors = model.addMVar(
      option_count, vtype=gp.GRB.BINARY, name="selector"
    )

    dense_storage = isinstance(self.features, np.ndarray)
    features = self.features[:half, :pair_count]
    if not dense_storage:
      features = features.tocsr()
    global_matrix = bmat([[
      features,
      csr_array(-self.margin[:half].reshape(-1, 1)),
    ]], format="csr")
    model.addMConstr(
      global_matrix,
      continuous,
      gp.GRB.GREATER_EQUAL,
      np.full(half, -1.0),
      name="global",
    )

    group_rows = []
    group_columns = []
    for group, domain in enumerate(self.domains):
      group_rows.extend([group] * len(domain))
      group_columns.extend(domain)
    group_matrix = coo_array(
      (
        np.ones(len(group_rows)),
        (group_rows, group_columns),
      ),
      shape=(len(self.domains), option_count),
    ).tocsr()
    model.addMConstr(
      group_matrix,
      selectors,
      gp.GRB.EQUAL,
      np.ones(len(self.domains)),
      name="one_per_group",
    )

    option_matrix = csr_array(np.asarray([
      self.option_features[option][:-1]
      for option in range(option_count)
    ], dtype=float))
    if selector_formulation == "indicator":
      # The old rigorous big-M is pair_count+1, which is necessarily loose
      # in the root relaxation.  Native indicators preserve the exact same
      # model while letting Gurobi derive local implications and cuts.
      option_matrix = option_matrix.tocsr()
      for option in range(option_count):
        start, end = option_matrix.indptr[option:option + 2]
        expression = gp.LinExpr(
          option_matrix.data[start:end].tolist(),
          [
            continuous[int(column)].item()
            for column in option_matrix.indices[start:end]
          ],
        )
        model.addGenConstrIndicator(
          selectors[option],
          True,
          expression,
          gp.GRB.EQUAL,
          -1.0,
          name=f"selected_zero_{option}",
        )
    elif selector_formulation == "big-m":
      big_m = pair_count + 1.0
      model.addConstr(
        option_matrix @ continuous[:pair_count] + big_m * selectors
        <= np.full(option_count, big_m - 1.0),
        name="selected_zero",
      )
    else:
      raise ValueError(
        "selector_formulation must be indicator or big-m"
      )
    model.setObjective(continuous[pair_count], gp.GRB.MAXIMIZE)
    model.optimize()

    status = (
      0 if model.Status == gp.GRB.OPTIMAL
      else 1 if model.Status == gp.GRB.TIME_LIMIT
      else 2 if model.Status in {gp.GRB.INFEASIBLE, gp.GRB.INF_OR_UNBD}
      else 4
    )
    if model.SolCount == 0:
      return None, SimpleNamespace(
        status=status, x=None, fun=None, message=str(model.Status)
      )
    values = np.concatenate((continuous.X, selectors.X))
    result = SimpleNamespace(
      status=status,
      x=values,
      fun=-float(continuous[pair_count].X),
      message=str(model.Status),
    )
    if continuous[pair_count].X <= 1e-9:
      return None, result
    selected = tuple(
      max(domain, key=lambda option: selectors[option].X)
      for domain in self.domains
    )
    return selected, result

  def normalized_joint_milp(
      self,
      timeout: float | None = None,
      backend: str = "scipy",
      *,
      relax_selectors: bool = False,
      selector_formulation: str = "indicator",
      threads: int = 4,
      soft_memory_limit_gb: float = 2.0,
  ):
    """Choose witnesses in the losslessly normalized zero-field model.

    A nonnegative zero-field Ising polynomial has the form

        Q(s) = C + sum(J[i,j] * s[i] * s[j]).

    Its constant is the hypercube average of ``Q`` and each pair coefficient
    is a Fourier coefficient.  Consequently ``C > 0`` for a nontrivial ideal
    encoding and ``abs(J[i,j]) <= C``.  Dividing by ``C`` therefore lets us
    fix the constant to one and every pair coupling to ``[-1, 1]`` without
    excluding any encoding.  The MILP maximizes the invalid-row margin in
    that normalization, removing the arbitrary coefficient bound used by
    :meth:`bounded_joint_milp`.

    Simultaneous bit complement leaves every spin-pair feature and the
    target-one predicate unchanged, so only one row from each complement
    pair is included.
    """
    if backend not in {"auto", "gurobi", "scipy"}:
      raise ValueError("backend must be auto, gurobi, or scipy")
    if relax_selectors and backend == "gurobi":
      raise ValueError("the selector relaxation uses the SciPy LP backend")
    if not relax_selectors and backend in {"auto", "gurobi"}:
      try:
        return self._normalized_joint_gurobi(
          timeout,
          selector_formulation=selector_formulation,
          threads=threads,
          soft_memory_limit_gb=soft_memory_limit_gb,
        )
      except (RuntimeError, ImportError):
        if backend == "gurobi":
          raise
    pair_count = self.features.shape[1] - 1
    option_count = len(self.option_for_id)
    margin_column = pair_count
    selector_offset = pair_count + 1
    variable_count = selector_offset + option_count
    row_indices: list[int] = []
    column_indices: list[int] = []
    values: list[float] = []
    lower: list[float] = []
    upper: list[float] = []

    def add(entries, minimum, maximum) -> None:
      row = len(lower)
      for column, value in entries:
        row_indices.append(row)
        column_indices.append(column)
        values.append(float(value))
      lower.append(minimum)
      upper.append(maximum)

    # Q = 1 + pair_features * J.  Rows in the first half are one exact
    # representative of the simultaneous-complement quotient.
    features = self.features.tocsr()
    for row in range(self.quotient_row_count):
      start, end = features.indptr[row:row + 2]
      entries = [
        (int(column), float(value))
        for column, value in zip(
          features.indices[start:end], features.data[start:end]
        )
        if column < pair_count
      ]
      if self.margin[row]:
        entries.append((margin_column, -1.0))
      add(entries, -1.0, np.inf)
    for domain in self.domains:
      add(
        ((selector_offset + option, 1.0) for option in domain),
        1.0,
        1.0,
      )

    # If a selector is active, 1 + features * J <= 0.  The corresponding
    # global valid-row constraint supplies the reverse inequality.  With
    # abs(J) <= 1, ``pair_count + 1`` is a rigorous big-M bound.
    big_m = pair_count + 1.0
    for option in range(option_count):
      add(
        (
          *((column, value) for column, value in enumerate(
            self.option_features[option][:-1]
          )),
          (selector_offset + option, big_m),
        ),
        -np.inf,
        big_m - 1.0,
      )

    matrix = coo_array(
      (values, (row_indices, column_indices)),
      shape=(len(lower), variable_count),
    ).tocsc()
    objective = np.zeros(variable_count)
    objective[margin_column] = -1.0
    options = {"presolve": True, "mip_rel_gap": 0.0}
    if timeout is not None:
      options["time_limit"] = max(0.0, timeout)
    result = milp(
      objective,
      integrality=(
        np.zeros(variable_count)
        if relax_selectors
        else np.concatenate((
          np.zeros(selector_offset), np.ones(option_count)
        ))
      ),
      bounds=Bounds(
        np.concatenate((
          np.full(pair_count, -1.0), (0.0,), np.zeros(option_count)
        )),
        np.concatenate((
          np.full(pair_count, 1.0), (2.0,), np.ones(option_count)
        )),
      ),
      constraints=LinearConstraint(
        matrix, np.asarray(lower), np.asarray(upper)
      ),
      options=options,
    )
    if result.status == 2:
      return None, result
    if result.x is None:
      raise TimeoutError(result.message)
    if result.x[margin_column] <= 1e-9:
      return None, result
    if relax_selectors:
      # A positive relaxed margin is only a necessary-condition pass.
      # Fractional selectors do not define a codebook.
      return (), result
    selected = tuple(
      max(domain, key=lambda option: result.x[selector_offset + option])
      for domain in self.domains
    )
    return selected, result

  def normalized_joint_lp_filter(
      self, timeout: float | None = None
  ):
    """Apply a sound continuous relaxation before exact witness selection.

    ``False`` means the relaxed model itself is infeasible or has zero
    optimum margin, which rigorously excludes the radix pair.  ``True`` only
    means that the pair survived the necessary-condition filter.  ``None``
    means the LP timed out without a usable point and must not be pruned.
    """
    try:
      relaxed, result = self.normalized_joint_milp(
        timeout, backend="scipy", relax_selectors=True
      )
    except TimeoutError:
      return None, None
    if result.status == 2:
      return False, result
    if relaxed is None and result.status == 0:
      return False, result
    return True, result

  def alternating_soft_zero_lp(
      self,
      *,
      restarts: int = 10,
      steps: int = 30,
      seed: int | None = None,
      margin_weight: float = 0.02,
      tolerance: float = 1e-8,
      separation_batch: int = 512,
      backend: str = "auto",
      timeout: float | None = None,
      threads: int = 2,
      soft_memory_limit_gb: float = 2.0,
      initial_selected: Sequence[int] | None = None,
  ):
    """Heuristically choose representatives using only continuous LPs.

    For a current representative choice, introduce ``t`` and minimize the
    largest selected-row energy while retaining global nonnegativity and
    rewarding a positive invalid-row margin.  Each residue group is then
    reassigned to its minimum-energy representative under the recovered
    couplings.  LP duals identify which representatives to perturb at a
    zero-margin fixed point.

    This is not a decision procedure: failure proves nothing.  Success is
    exactified by the ordinary fixed-codebook coefficient recovery and then
    exhaustively verified, so the heuristic never weakens soundness.  In
    practice it recovers the prime-43 certificate in a few iterations and
    crosses the old prime-47 joint-MILP timeout frontier.
    """
    if restarts < 1 or steps < 1:
      raise ValueError("restarts and steps must be positive")
    if margin_weight <= 0:
      raise ValueError("margin weight must be positive")
    if separation_batch < 0:
      raise ValueError("separation batch must be nonnegative")
    if backend not in {"auto", "gurobi", "scipy"}:
      raise ValueError("backend must be auto, gurobi, or scipy")
    if threads < 1:
      raise ValueError("threads must be positive")
    if soft_memory_limit_gb <= 0:
      raise ValueError("soft memory limit must be positive")
    gp = None
    gurobi_environment = None
    if backend in {"auto", "gurobi"}:
      try:
        import gurobipy as gp
      except ImportError:
        if backend == "gurobi":
          raise RuntimeError(
            "the Gurobi backend requires the gurobipy package"
          ) from None
    if gp is not None:
      try:
        gurobi_environment = gp.Env(empty=True)
        gurobi_environment.setParam("OutputFlag", 0)
        gurobi_environment.start()
      except gp.GurobiError as error:
        if backend == "gurobi":
          raise RuntimeError(
            "Gurobi could not start with the configured license"
          ) from error
        gp = None
        gurobi_environment = None
    active_backend = "gurobi" if gp is not None else "scipy"
    deadline = None if timeout is None else time.monotonic() + timeout
    pair_count = self.features.shape[1] - 1
    half = self.quotient_row_count
    dense_storage = isinstance(self.features, np.ndarray)
    features = self.features[:half, :pair_count]
    if not dense_storage:
      features = features.tocsr()
    margins = self.margin[:half]
    domains = tuple(tuple(domain) for domain in self.domains)
    if initial_selected is not None:
      initial_selected = tuple(map(int, initial_selected))
      if (
          len(initial_selected) != len(domains)
          or any(
            option not in domain
            for option, domain in zip(initial_selected, domains)
          )
      ):
        raise ValueError(
          "initial selection must choose one option from every domain"
        )
    generator = random.Random(self.seed if seed is None else seed)
    best: dict[str, object] | None = None
    timed_out = False
    if separation_batch:
      stride = max(1, half // separation_batch)
      initial_active_rows = set(range(0, half, stride))
    else:
      initial_active_rows = set(range(half))

    for restart in range(restarts):
      if deadline is not None and time.monotonic() >= deadline:
        timed_out = True
        break
      # Counterexamples are local to the current descent trajectory.  Keeping
      # every row from an abandoned restart makes later LPs unnecessarily
      # dense and can erase most of the benefit of restarting.
      active_rows = set(initial_active_rows)
      selected = (
        list(initial_selected)
        if restart == 0 and initial_selected is not None
        else [generator.choice(domain) for domain in domains]
      )
      gurobi_model = None
      gurobi_couplings = None
      gurobi_margin = None
      gurobi_soft_zero = None
      gurobi_selected = []
      if active_backend == "gurobi":
        assert gp is not None
        gurobi_model = gp.Model(
          "alternating_modular_codebook", env=gurobi_environment
        )
        gurobi_model.Params.OutputFlag = 0
        gurobi_model.Params.Method = 1
        gurobi_model.Params.LPWarmStart = 2
        gurobi_model.Params.Presolve = 0
        gurobi_model.Params.NumericFocus = 1
        gurobi_model.Params.Threads = threads
        gurobi_model.Params.SoftMemLimit = soft_memory_limit_gb
        gurobi_couplings = gurobi_model.addVars(
          pair_count, lb=-1.0, ub=1.0, name="coupling"
        )
        gurobi_margin = gurobi_model.addVar(
          lb=0.0, ub=2.0, name="margin"
        )
        gurobi_soft_zero = gurobi_model.addVar(
          lb=0.0, ub=pair_count + 1.0, name="soft_zero"
        )
        gurobi_model.setObjective(
          gurobi_soft_zero - margin_weight * gurobi_margin,
          gp.GRB.MINIMIZE,
        )

        def add_gurobi_global(row: int) -> None:
          if dense_storage:
            indices = range(pair_count)
            values = features[row]
          else:
            begin, end = features.indptr[row:row + 2]
            indices = features.indices[begin:end]
            values = features.data[begin:end]
          expression = gp.LinExpr(
            [float(value) for value in values],
            [gurobi_couplings[int(index)] for index in indices],
          )
          if margins[row]:
            expression -= gurobi_margin
          gurobi_model.addLConstr(
            expression, gp.GRB.GREATER_EQUAL, -1.0
          )

        for row in sorted(active_rows):
          add_gurobi_global(row)
        gurobi_model.update()
      for step in range(steps):
        if deadline is not None and time.monotonic() >= deadline:
          timed_out = True
          break
        if active_backend == "gurobi":
          assert gp is not None
          assert gurobi_model is not None
          assert gurobi_couplings is not None
          assert gurobi_soft_zero is not None
          if gurobi_selected:
            gurobi_model.remove(gurobi_selected)
            gurobi_model.update()
          gurobi_selected = []
          for option in selected:
            option_features = self.option_features[option][:-1]
            expression = gp.LinExpr(
              [float(value) for value in option_features if value],
              [
                gurobi_couplings[index]
                for index, value in enumerate(option_features) if value
              ],
            )
            gurobi_selected.append(gurobi_model.addLConstr(
              expression - gurobi_soft_zero,
              gp.GRB.LESS_EQUAL,
              -1.0,
            ))
          gurobi_model.update()
        else:
          zeros = csr_array(np.asarray([
            self.option_features[option][:-1] for option in selected
          ], dtype=float))
          selected_constraints = bmat([[
            zeros,
            csr_array((len(selected), 1)),
            csr_array(-np.ones((len(selected), 1))),
          ]], format="csr")
          objective = np.zeros(pair_count + 2)
          objective[-2] = -margin_weight
          objective[-1] = 1.0
        # Generate the global nonnegativity/margin rows lazily.  Dense width-8
        # radices have 32,768 complement orbits, but only a small active set
        # normally supports the LP vertex.  Separation evaluates every row
        # before accepting a candidate, so this is equivalent to the dense
        # formulation up to the stated floating tolerance.
        solved = False
        while True:
          if deadline is not None and time.monotonic() >= deadline:
            if best is None:
              best = {}
            best["timed_out"] = True
            return None, None, None, best
          if active_backend == "gurobi":
            assert gp is not None
            assert gurobi_model is not None
            assert gurobi_couplings is not None
            assert gurobi_margin is not None
            if deadline is not None:
              gurobi_model.Params.TimeLimit = max(
                0.0, deadline - time.monotonic()
              )
            gurobi_model.optimize()
            if gurobi_model.Status == gp.GRB.TIME_LIMIT:
              timed_out = True
              break
            if gurobi_model.Status != gp.GRB.OPTIMAL:
              break
            candidate_couplings = np.asarray([
              gurobi_couplings[index].X for index in range(pair_count)
            ])
            candidate_margin = float(gurobi_margin.X)
          else:
            active = np.asarray(sorted(active_rows), dtype=int)
            active_features = (
              csr_array(features[active], dtype=float)
              if dense_storage else features[active]
            )
            base = bmat([[
              -active_features,
              csr_array(margins[active].reshape(-1, 1)),
              csr_array((len(active), 1)),
            ]], format="csr")
            matrix = bmat([[base], [selected_constraints]], format="csr")
            right_hand_side = np.concatenate((
              np.ones(len(active)), -np.ones(len(selected))
            ))
            result = linprog(
              objective,
              A_ub=matrix,
              b_ub=right_hand_side,
              bounds=(
                [(-1.0, 1.0)] * pair_count
                + [(0.0, 2.0), (0.0, pair_count + 1.0)]
              ),
              method="highs",
            )
            if result.x is None:
              break
            candidate_couplings = result.x[:pair_count]
            candidate_margin = float(result.x[-2])
          energies = 1.0 + features @ candidate_couplings
          violation = margins * candidate_margin - energies
          violated = np.flatnonzero(violation > tolerance)
          if not len(violated):
            break
          batch = separation_batch or len(violated)
          worst = violated[np.argsort(violation[violated])[-batch:]]
          new_rows = [
            int(row) for row in worst if int(row) not in active_rows
          ]
          if not new_rows:
            break
          active_rows.update(new_rows)
          if active_backend == "gurobi":
            for row in new_rows:
              add_gurobi_global(row)
            gurobi_model.update()
        if active_backend == "gurobi":
          if timed_out or gurobi_model.Status != gp.GRB.OPTIMAL:
            break
          couplings = candidate_couplings
          margin = candidate_margin
          soft_zero_bound = float(gurobi_soft_zero.X)
          selected_duals = np.asarray([
            constraint.Pi for constraint in gurobi_selected
          ], dtype=float)
          solved = True
        elif result.x is not None:
          couplings = result.x[:pair_count]
          margin = float(result.x[-2])
          soft_zero_bound = float(result.x[-1])
          selected_duals = np.asarray(
            result.ineqlin.marginals[-len(selected):], dtype=float
          )
          solved = True
        if not solved:
          break
        minimum_energies = []
        updated = []
        for domain in domains:
          energies = tuple(
            1.0 + float(np.dot(
              self.option_features[option][:-1], couplings
            ))
            for option in domain
          )
          choice = min(range(len(domain)), key=energies.__getitem__)
          minimum_energies.append(energies[choice])
          updated.append(domain[choice])
        score = (
          max(minimum_energies),
          -margin,
          sum(minimum_energies),
        )
        if best is None or score < tuple(best["score"]):
          best = {
            "score": score,
            "restart": restart,
            "step": step,
            "soft_zero_bound": soft_zero_bound,
            "normalized_margin": margin,
            "selected_options": tuple(updated),
            "active_global_rows": len(active_rows),
            "backend": active_backend,
          }
        if max(minimum_energies) <= tolerance and margin > tolerance:
          found = {
            "score": score,
            "restart": restart,
            "step": step,
            "soft_zero_bound": soft_zero_bound,
            "normalized_margin": margin,
            "selected_options": tuple(updated),
            "active_global_rows": len(active_rows),
            "backend": active_backend,
            "timed_out": False,
          }
          return tuple(updated), couplings, margin, found
        if updated == selected:
          # At a zero-margin fixed point, the dual multipliers on the
          # selected-row constraints identify precisely which representative
          # choices prevent a positive invalid-row margin.  Shake a few of
          # those groups instead of unrelated equal-energy groups.
          supported = sorted(
            range(len(domains)),
            key=lambda group: abs(selected_duals[group]),
            reverse=True,
          )
          supported = [
            group for group in supported
            if abs(selected_duals[group]) > tolerance
          ] or list(range(len(domains)))
          count = min(3, max(1, len(supported) // 8))
          for group in supported[:count]:
            alternatives = [
              option for option in domains[group]
              if option != selected[group]
            ]
            if alternatives:
              updated[group] = generator.choice(alternatives)
        selected = updated
    if best is None:
      best = {}
    best["timed_out"] = timed_out
    return None, None, None, best

  def _numerical_farkas(self, selected: Sequence[int]):
    zeros = csr_array(np.asarray([
      self.option_features[option] for option in selected
    ], dtype=float))
    row_count, feature_count = self.features.shape
    zero_count = len(selected)
    equality = bmat([
      [self.features.T, zeros.T, -zeros.T],
      [csr_array(self.margin.reshape(1, -1)), None, None],
    ], format="csc")
    result = linprog(
      np.concatenate((
        np.full(row_count, 1e-7), np.ones(2 * zero_count)
      )),
      A_eq=equality,
      b_eq=np.concatenate((np.zeros(feature_count), (1.0,))),
      bounds=(0.0, None),
      method="highs",
    )
    if result.status == 2:
      return None
    if result.x is None:
      raise RuntimeError(result.message)
    return result

  def farkas_support(self, selected: Sequence[int]) -> tuple[int, ...] | None:
    """Return indices of selected orbit options used by a numerical ray."""
    numerical = self._numerical_farkas(selected)
    if numerical is None:
      return None
    row_count = len(self.rows)
    zero_count = len(selected)
    signed_zero = (
      numerical.x[row_count:row_count + zero_count]
      - numerical.x[row_count + zero_count:]
    )
    return tuple(
      index for index, value in enumerate(signed_zero)
      if abs(value) > 1e-9
    )

  def shrink_core(
      self, selected: Sequence[int], support: Sequence[int]
  ) -> tuple[int, ...]:
    core = list(support)
    for index in tuple(core):
      trial = tuple(selected[item] for item in core if item != index)
      if self.primal(trial).status == 2:
        core.remove(index)
    return tuple(core)

  def exact_farkas_clause(
      self, selected: Sequence[int], tolerance: float = 1e-9
  ) -> tuple[tuple[int, ...], dict[str, object]] | None:
    numerical = self._numerical_farkas(selected)
    if numerical is None:
      return None
    row_count = len(self.rows)
    zero_count = len(selected)
    lower = numerical.x[:row_count]
    signed_zero = (
      numerical.x[row_count:row_count + zero_count]
      - numerical.x[row_count + zero_count:]
    )
    active: list[tuple[str, int, float]] = [
      ("lower", row, float(value))
      for row, value in enumerate(lower) if value > tolerance
    ] + [
      ("zero", zero, float(value))
      for zero, value in enumerate(signed_zero) if abs(value) > tolerance
    ]
    if not active:
      return None

    count = len(active)
    normalization = max(
      range(count), key=lambda index: abs(active[index][2])
    )
    equations: list[list[Fraction]] = []
    for column in range(self.features.shape[1]):
      equation = []
      for kind, index, _approximate in active:
        source = (
          self.integer_features[index]
          if kind == "lower"
          else self.option_features[selected[index]]
        )
        equation.append(Fraction(source[column]))
      equation.append(Fraction(0))
      equations.append(equation)
    normalized = [Fraction(0)] * (count + 1)
    normalized[normalization] = Fraction(1)
    normalized[-1] = Fraction(1)
    equations.append(normalized)

    pivot_row = 0
    pivots = []
    for column in range(count):
      chosen = next((
        row for row in range(pivot_row, len(equations))
        if equations[row][column]
      ), None)
      if chosen is None:
        continue
      equations[pivot_row], equations[chosen] = (
        equations[chosen], equations[pivot_row]
      )
      pivot = equations[pivot_row][column]
      equations[pivot_row] = [
        value / pivot for value in equations[pivot_row]
      ]
      for row in range(pivot_row + 1, len(equations)):
        multiplier = equations[row][column]
        if multiplier:
          equations[row] = [
            value - multiplier * basis
            for value, basis in zip(equations[row], equations[pivot_row])
          ]
      pivots.append(column)
      pivot_row += 1
    if len(pivots) != count:
      raise RuntimeError("the numerical Farkas support was not exactifiable")
    weights = [Fraction(0)] * count
    for row, column in reversed(tuple(enumerate(pivots))):
      weights[column] = equations[row][-1] - sum(
        equations[row][later] * weights[later]
        for later in range(column + 1, count)
      )
    if any(
        weight < 0 for weight, item in zip(weights, active)
        if item[0] == "lower"
    ):
      weights = [-weight for weight in weights]
    if any(
        weight < 0 for weight, item in zip(weights, active)
        if item[0] == "lower"
    ):
      raise RuntimeError("exact Farkas lower weights have mixed signs")

    moments = [Fraction(0)] * self.features.shape[1]
    contradiction = Fraction(0)
    lower_rows = []
    zero_options = []
    for weight, (kind, index, _approximate) in zip(weights, active):
      if not weight:
        continue
      source = (
        self.integer_features[index]
        if kind == "lower"
        else self.option_features[selected[index]]
      )
      for column, feature in enumerate(source):
        moments[column] += weight * feature
      if kind == "lower":
        contradiction += weight * int(self.margin[index])
        lower_rows.append({
          "row": index,
          "weight": _fraction(weight),
        })
      else:
        zero_options.append((selected[index], weight))
    if any(moments) or contradiction <= 0:
      raise RuntimeError("invalid exact zero-field Farkas reconstruction")
    clause = tuple(sorted(
      option for option, _weight in zero_options
      if len(self.domains[self.group_for_option[option]]) > 1
    ))
    return clause, {
      "lower_rows": lower_rows,
      "zero_options": [
        {"option": option, "weight": _fraction(weight)}
        for option, weight in zero_options
      ],
      "contradiction": _fraction(contradiction),
    }

  def complete_codebook(
      self, selected: Sequence[int]
  ) -> dict[tuple[int, int], tuple[int, ...]]:
    result = {}
    for semantic, option in zip(self.group_semantics, selected):
      left, right = self.option_for_id[option]
      row = (
        tuple((left >> bit) & 1 for bit in range(self.width))
        + tuple((right >> bit) & 1 for bit in range(self.width))
      )
      result[semantic] = row
      complement_semantic = (
        (-semantic[0]) % self.modulus,
        (-semantic[1]) % self.modulus,
      )
      result[complement_semantic] = tuple(
        1 - bit for bit in row
      )
    return result


class IncrementalSatComplementMaster:
  """Persistent CDCL master for complement-orbit representative choices."""

  def __init__(
      self,
      codebook: ComplementInvariantCegar,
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
    self.variable_for_option = {
      option: option + 1 for option in range(len(codebook.option_for_id))
    }
    self.option_for_variable = {
      variable: option
      for option, variable in self.variable_for_option.items()
    }
    self.solver = Solver(name=backend)
    self.phase_preferences: dict[int, int] = {}
    top = len(self.variable_for_option)
    for group, domain in enumerate(codebook.domains):
      options = sorted(domain)
      literals = [self.variable_for_option[option] for option in options]
      encoded = CardEnc.equals(
        lits=literals,
        bound=1,
        top_id=top,
        encoding=EncType.seqcounter,
      )
      top = encoded.nv
      self.solver.append_formula(encoded.clauses)
      preferred = min(
        options,
        key=lambda option: (
          (
            (option * 0x9E3779B1)
            ^ (codebook.seed + group * 0x85EBCA77)
          ) & 0xFFFFFFFF,
          option,
        ),
      )
      for option in options:
        variable = self.variable_for_option[option]
        self.phase_preferences[variable] = (
          variable if option == preferred else -variable
        )
    self.unsat = False
    for clause in clauses:
      self.add_nogood(clause)

  def add_nogood(self, options: Sequence[int]) -> None:
    literals = [
      -self.variable_for_option[option]
      for option in options if option in self.variable_for_option
    ]
    if not literals:
      self.unsat = True
      self.solver.add_clause([])
    else:
      self.solver.add_clause(literals)

  def solve(self) -> tuple[int, ...] | None:
    self.solver.set_phases(list(self.phase_preferences.values()))
    if self.unsat or not self.solver.solve():
      return None
    positive = {
      literal for literal in self.solver.get_model()
      if literal > 0 and literal in self.option_for_variable
    }
    selected = []
    for domain in self.codebook.domains:
      chosen = [
        option for option in domain
        if self.variable_for_option[option] in positive
      ]
      if len(chosen) != 1:
        raise RuntimeError("incremental SAT returned an invalid one-hot model")
      selected.append(chosen[0])
    return tuple(selected)

  def delete(self) -> None:
    self.solver.delete()


class PersistentGurobiComplementTheory:
  """Warm normalized LP/dual oracle for the complement-quotient master."""

  def __init__(
      self,
      codebook: ComplementInvariantCegar,
      *,
      threads: int = 2,
      soft_memory_limit_gb: float = 4.0,
      initial_global_rows: int = 2048,
      separation_batch: int = 512,
  ) -> None:
    try:
      import gurobipy as gp
    except ImportError as error:
      raise RuntimeError("the persistent theory oracle requires Gurobi") from error

    self.gp = gp
    self.codebook = codebook
    if initial_global_rows < 1:
      raise ValueError("initial global row count must be positive")
    if separation_batch < 1:
      raise ValueError("theory separation batch must be positive")
    self.separation_batch = separation_batch
    self.model = gp.Model("persistent_complement_theory")
    self.model.Params.OutputFlag = 0
    self.model.Params.Method = 1
    self.model.Params.LPWarmStart = 2
    self.model.Params.Presolve = 0
    self.model.Params.DualReductions = 0
    self.model.Params.InfUnbdInfo = 1
    self.model.Params.Threads = threads
    self.model.Params.SoftMemLimit = soft_memory_limit_gb

    pair_count = codebook.features.shape[1] - 1
    half = codebook.quotient_row_count
    self.features = codebook.features[:half, :pair_count].tocsr()
    self.margins = codebook.margin[:half]
    self.inactive_zero_rhs = float(pair_count)
    self.variables = self.model.addMVar(
      pair_count + 1,
      lb=np.concatenate((np.full(pair_count, -1.0), (0.0,))),
      ub=np.concatenate((np.full(pair_count, 1.0), (2.0,))),
      name="normalized",
    )
    self.couplings = self.variables[:pair_count]
    self.margin = self.variables[pair_count]
    stride = max(1, half // min(half, initial_global_rows))
    self.active_global_rows = set(range(0, half, stride))
    self._add_global_rows(sorted(self.active_global_rows))
    self.zero_upper = {}
    for option in range(len(codebook.option_for_id)):
      self.zero_upper[option] = self.model.addConstr(
        np.asarray(codebook.option_features[option][:-1], dtype=float)
        @ self.couplings <= self.inactive_zero_rhs,
        name=f"candidate_zero_{option}",
      )
    self.model.setObjective(self.margin, gp.GRB.MAXIMIZE)
    self.active: tuple[int, ...] = ()
    self.model.update()

  def _add_global_rows(self, rows: Sequence[int]) -> None:
    if not rows:
      return
    indices = np.asarray(rows, dtype=int)
    matrix = bmat([[
      self.features[indices],
      csr_array(-self.margins[indices].reshape(-1, 1)),
    ]], format="csr")
    self.model.addMConstr(
      matrix,
      self.variables,
      self.gp.GRB.GREATER_EQUAL,
      np.full(len(rows), -1.0),
      name="global",
    )

  def check(
      self,
      selected: Sequence[int],
      timeout: float | None,
  ) -> tuple[str, tuple[float, ...] | tuple[int, ...]]:
    gp = self.gp
    for option in self.active:
      self.zero_upper[option].RHS = self.inactive_zero_rhs
    for option in selected:
      self.zero_upper[option].RHS = -1.0
    self.active = tuple(selected)
    deadline = None if timeout is None else time.monotonic() + timeout
    while True:
      if deadline is not None:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
          return "timeout", ()
        self.model.Params.TimeLimit = remaining
      self.model.optimize()
      if self.model.Status == gp.GRB.OPTIMAL:
        if self.margin.X <= 1e-9:
          support = tuple(
            index for index, option in enumerate(selected)
            if abs(float(self.zero_upper[option].Pi)) > 1e-9
          )
          return "unsat", support
        couplings = np.asarray(self.couplings.X, dtype=float)
        margin = float(self.margin.X)
        slack = (
          1.0 + self.features @ couplings - self.margins * margin
        )
        violated = np.flatnonzero(slack < -1e-8)
        new_rows = [
          int(row) for row in violated
          if int(row) not in self.active_global_rows
        ]
        if not new_rows:
          if len(violated):
            return "numerical", ()
          return "sat", tuple(float(value) for value in couplings)
        new_rows.sort(key=lambda row: float(slack[row]))
        batch = new_rows[:self.separation_batch]
        self.active_global_rows.update(batch)
        self._add_global_rows(batch)
        self.model.update()
        continue
      if self.model.Status == gp.GRB.INFEASIBLE:
        support = tuple(
          index for index, option in enumerate(selected)
          if abs(float(self.zero_upper[option].FarkasDual)) > 1e-9
        )
        return "unsat", support
      if self.model.Status == gp.GRB.TIME_LIMIT:
        return "timeout", ()
      if self.model.Status == gp.GRB.NUMERIC:
        return "numerical", ()
      raise RuntimeError(
        f"persistent Gurobi theory returned status {self.model.Status}"
      )

  def shrink_support(
      self,
      selected: Sequence[int],
      support: Sequence[int],
      timeout: float | None,
  ) -> tuple[int, ...]:
    deadline = None if timeout is None else time.monotonic() + timeout
    core = list(support)
    for index in tuple(core):
      remaining = None if deadline is None else deadline - time.monotonic()
      if remaining is not None and remaining <= 0:
        break
      trial = [selected[item] for item in core if item != index]
      status, _result = self.check(trial, remaining)
      if status == "unsat":
        core.remove(index)
      elif status in {"timeout", "numerical"}:
        break
    return tuple(core)

  def delete(self) -> None:
    self.model.dispose()


def _save(path: Path, payload: dict[str, object]) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(
    json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8"
  )
  temporary.replace(path)


def main() -> None:
  process_started = time.monotonic()
  parser = argparse.ArgumentParser()
  parser.add_argument("modulus", type=int)
  parser.add_argument("--target", type=int, default=1)
  parser.add_argument("--left-basis", type=parse_basis, required=True)
  parser.add_argument("--right-basis", type=parse_basis)
  parser.add_argument("--iterations", type=int, default=100)
  parser.add_argument("--timeout", type=float)
  parser.add_argument("--seed", type=int, default=0)
  parser.add_argument("--checkpoint", type=Path)
  parser.add_argument(
    "--checkpoint-every",
    type=int,
    default=100,
    help="atomically save every N learned clauses; zero disables it",
  )
  parser.add_argument(
    "--master",
    choices=("sat", "csp"),
    default="sat",
    help="persistent CDCL or the reference rebuilding finite-domain master",
  )
  parser.add_argument(
    "--sat-backend",
    default="cadical195",
    help="PySAT backend used by the persistent complement master",
  )
  parser.add_argument(
    "--theory-backend",
    choices=("gurobi", "scipy"),
    default="gurobi",
    help="persistent normalized Gurobi LP or the reference SciPy oracle",
  )
  parser.add_argument("--shrink-farkas", action="store_true")
  parser.add_argument(
    "--shrink-farkas-every",
    type=int,
    default=0,
    metavar="N",
    help=(
      "deletion-shrink every Nth clause and learn full supports between "
      "them; zero disables adaptive shrinking"
    ),
  )
  parser.add_argument(
    "--exact-certificate-every",
    type=int,
    default=1,
    metavar="N",
    help=(
      "rationally certify every Nth theory conflict; values above one make "
      "intermediate nogoods heuristic but SAT results remain exact"
    ),
  )
  parser.add_argument("--progress-every", type=int, default=1)
  parser.add_argument(
    "--no-balanced-coordinate-flip",
    action="store_true",
    help=(
      "disable the transferable half-size-three coordinate-flip recognizer "
      "family for controlled baseline comparisons"
    ),
  )
  parser.add_argument(
    "--balanced-flip-half-sizes",
    type=int,
    nargs="+",
    default=(3, 4, 5),
    help=(
      "balanced coordinate-flip half-sizes tried in increasing order; "
      "fixed small sizes remain exact combinatorial recognizers"
    ),
  )
  joint = parser.add_mutually_exclusive_group()
  joint.add_argument("--joint-milp-bound", type=float)
  joint.add_argument("--normalized-joint-milp", action="store_true")
  joint.add_argument("--alternating-lp", action="store_true")
  parser.add_argument("--restarts", type=int, default=10)
  parser.add_argument("--steps", type=int, default=30)
  parser.add_argument("--soft-margin-weight", type=float, default=0.02)
  parser.add_argument(
    "--initial-source-modulus",
    type=int,
    help=(
      "initialize the first alternating restart from the minimum-energy "
      "options of an equal-width zero-auxiliary catalog QUBO"
    ),
  )
  parser.add_argument("--initial-source-target", type=int, default=1)
  parser.add_argument(
    "--separation-batch",
    type=int,
    default=512,
    help=(
      "maximum violated global rows added per alternating-LP separation "
      "round; zero requests the dense all-rows formulation"
    ),
  )
  parser.add_argument("--threads", type=int, default=2)
  parser.add_argument("--soft-memory-limit-gb", type=float, default=2.0)
  parser.add_argument(
    "--theory-initial-rows",
    type=int,
    default=2048,
    help="evenly spaced global rows loaded before exact separation",
  )
  parser.add_argument(
    "--theory-separation-batch",
    type=int,
    default=512,
    help="maximum violated global rows added per separation round",
  )
  parser.add_argument(
    "--lp-backend",
    choices=("auto", "gurobi", "scipy"),
    default="auto",
    help="LP/MILP backend; auto prefers Gurobi when installed",
  )
  parser.add_argument(
    "--selector-formulation",
    choices=("indicator", "big-m"),
    default="indicator",
    help=(
      "Gurobi formulation for joint witness selection; native indicators "
      "avoid the weak normalized big-M relaxation"
    ),
  )
  args = parser.parse_args()
  if args.progress_every < 0:
    raise ValueError("progress interval must be nonnegative")
  if args.checkpoint_every < 0:
    raise ValueError("checkpoint interval must be nonnegative")
  if args.shrink_farkas_every < 0:
    raise ValueError("Farkas shrink interval must be nonnegative")
  if args.exact_certificate_every < 1:
    raise ValueError("exact certificate interval must be positive")
  if args.threads < 1:
    raise ValueError("threads must be positive")
  if args.soft_memory_limit_gb <= 0:
    raise ValueError("soft memory limit must be positive")
  if args.theory_initial_rows < 1:
    raise ValueError("initial theory row count must be positive")
  if args.theory_separation_batch < 1:
    raise ValueError("theory separation batch must be positive")
  if not args.balanced_flip_half_sizes or any(
      size < 1 for size in args.balanced_flip_half_sizes
  ):
    raise ValueError("balanced-flip half-sizes must be positive")
  right_basis = args.right_basis or args.left_basis
  clauses = []
  certificates = []
  completed = 0
  heuristic_clauses = 0
  trade_clauses = 0
  trade_kind_counts: dict[str, int] = {}
  clause_kinds: list[str] = []
  saved_status = None
  if args.checkpoint is not None and args.checkpoint.exists():
    saved = json.loads(args.checkpoint.read_text(encoding="utf-8"))
    saved_status = saved.get("status")
    expected = (
      args.modulus, args.target % args.modulus,
      list(args.left_basis), list(right_basis)
    )
    actual = (
      saved["modulus"], saved.get("target", 1) % saved["modulus"],
      saved["left_basis"], saved["right_basis"]
    )
    if actual != expected:
      raise ValueError("checkpoint does not match the requested search")
    clauses = saved.get("clauses", ())
    certificates = list(saved.get("certificates", ()))
    completed = int(saved.get("iterations", 0))
    heuristic_clauses = int(saved.get(
      "heuristic_clauses",
      max(0, len(clauses) - len(certificates)),
    ))
    trade_clauses = int(saved.get("trade_clauses", 0))
    trade_kind_counts = {
      str(kind): int(count)
      for kind, count in saved.get("trade_kind_counts", {}).items()
    }
    clause_kinds = list(map(str, saved.get(
      "clause_kinds", ("legacy_unknown",) * len(clauses)
    )))
    if len(clause_kinds) != len(clauses):
      raise ValueError("checkpoint clause kinds are not aligned with clauses")

  solver = ComplementInvariantCegar(
    args.modulus,
    args.left_basis,
    right_basis,
    clauses,
    target=args.target,
    seed=args.seed,
    quotient_features=True,
    dense_features=args.alternating_lp,
  )
  initial_selected = None
  if args.initial_source_modulus is not None:
    source = load_modular_cache().get((
      args.initial_source_modulus,
      args.initial_source_target % args.initial_source_modulus,
      False,
    ))
    if source is None:
      raise ValueError("initial-source catalog entry is missing")
    if (
        int(source[0]) != solver.width
        or int(source[1]) != solver.width
        or source[7]
    ):
      raise ValueError(
        "initial-source QUBO must have equal operand width and no auxiliaries"
      )
    source_coefficients = tuple(source[6])

    def source_energy(option):
      left, right = solver.option_for_id[option]
      original = (
        tuple((left >> bit) & 1 for bit in range(solver.width))
        + tuple((right >> bit) & 1 for bit in range(solver.width))
      )
      return (
        qubo_energy(source_coefficients, original, ()),
        sum(original),
        option,
      )

    initial_selected = tuple(
      min(domain, key=source_energy) for domain in solver.domains
    )
  deadline = None if args.timeout is None else time.monotonic() + args.timeout
  loop_started = time.monotonic()
  status = "unknown"
  coefficients: tuple[int | float, ...] = ()
  selected_options: tuple[int, ...] = ()
  normalized_margin: float | None = None

  def payload() -> dict[str, object]:
    return {
      "search": "complement-invariant-zero-field-cegar",
      "modulus": args.modulus,
      "target": args.target % args.modulus,
      "left_basis": list(args.left_basis),
      "right_basis": list(right_basis),
      "iterations": completed,
      "status": status,
      "group_sizes": [len(group) for group in solver.groups],
      "clauses": [list(clause) for clause in solver.clauses],
      "clause_kinds": clause_kinds,
      "certificates": certificates,
      "heuristic_clauses": heuristic_clauses,
      "trade_clauses": trade_clauses,
      "trade_kind_counts": trade_kind_counts,
      "balanced_coordinate_flip_enabled": (
        not args.no_balanced_coordinate_flip
      ),
      "balanced_flip_half_sizes": list(args.balanced_flip_half_sizes),
      "elapsed_seconds": round(time.monotonic() - process_started, 6),
      "loop_seconds": round(time.monotonic() - loop_started, 6),
      "coefficients": list(coefficients),
      "selected_options": list(selected_options),
      "normalized_margin": normalized_margin,
    }

  if args.alternating_lp:
    try:
      selected, found_couplings, found_margin, diagnostic = (
        solver.alternating_soft_zero_lp(
          restarts=args.restarts,
          steps=args.steps,
          seed=args.seed,
          margin_weight=args.soft_margin_weight,
          separation_batch=args.separation_batch,
          backend=args.lp_backend,
          timeout=args.timeout,
          threads=args.threads,
          soft_memory_limit_gb=args.soft_memory_limit_gb,
          initial_selected=initial_selected,
        )
      )
    except TimeoutError:
      selected = None
      found_margin = None
      diagnostic = None
    normalized_margin = found_margin
    if selected is None:
      status = (
        "timeout"
        if diagnostic is not None and diagnostic.get("timed_out")
        else "unknown"
      )
    else:
      selected_options = tuple(selected)
      coefficients = _integerize(_spin_couplings_to_boolean_qubo(
        found_couplings, solver.problem.n
      ))
      verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          solver.problem, coefficients, 0
        )
      )
      if not verified and solver.problem.n >= 20:
        # Do not materialize the legacy million-row Python-tuple recovery LP.
        # Preserve the valuable selected codebook for a separate bounded
        # exactifier without risking tens of GiB in a breadth campaign.
        status = "numerical_candidate"
        if diagnostic is None:
          diagnostic = {}
        diagnostic["recovery_message"] = message
      elif not verified:
        fixed = synthesize_existential_modular_multiplication_qubo_scipy(
          solver.problem,
          coefficient_bound=None,
          fixed_codebook=solver.complete_codebook(selected),
        )
        if fixed.status != "sat":
          raise RuntimeError(
            "alternating LP found witnesses but fixed-codebook coefficient "
            "recovery failed: " + fixed.message
          )
        coefficients = _integerize(fixed.coefficients)
        verified, message, _witnesses = (
          verify_existential_modular_multiplication_qubo(
            solver.problem, coefficients, 0
          )
        )
      if not verified and solver.problem.n < 20:
        # HiGHS/Gurobi can return an excellent but slightly non-vertex
        # floating solution whose entrywise rational reconstruction crosses
        # one global nonnegativity facet.  The selected codebook is still
        # useful: retry it with the exact integer nullspace/perceptron route
        # before discarding a successful witness search.
        exact = direct_codebook_modular_multiplication_qubo(
          solver.problem, solver.complete_codebook(selected)
        )
        if exact.status != "sat":
          raise RuntimeError(
            "alternating-LP rational reconstruction failed: "
            f"{message}; exact fallback: {exact.message}"
          )
        coefficients = exact.coefficients
        verified, message, _witnesses = (
          verify_existential_modular_multiplication_qubo(
            solver.problem, coefficients, 0
          )
        )
        if not verified:
          raise RuntimeError(
            "alternating-LP exact fallback failed verification: " + message
          )
      if verified:
        status = "sat"
        completed = 1
    result_payload = payload()
    result_payload["search"] = "complement-invariant-alternating-soft-zero-lp"
    result_payload["diagnostic"] = diagnostic
    if (
        args.checkpoint is not None
        and not (saved_status == "sat" and status != "sat")
    ):
      _save(args.checkpoint, result_payload)
    print(json.dumps(result_payload), flush=True)
    return

  if args.normalized_joint_milp:
    try:
      selected, result = solver.normalized_joint_milp(
        args.timeout,
        backend=args.lp_backend,
        selector_formulation=args.selector_formulation,
        threads=args.threads,
        soft_memory_limit_gb=args.soft_memory_limit_gb,
      )
    except TimeoutError:
      selected = None
      result = None
      status = "timeout"
    else:
      if result.x is not None:
        normalized_margin = float(-result.fun)
      if selected is None:
        status = "timeout" if result.status == 1 else "unsat"
      else:
        selected_options = tuple(selected)
        fixed = synthesize_existential_modular_multiplication_qubo_scipy(
          solver.problem,
          coefficient_bound=None,
          fixed_codebook=solver.complete_codebook(selected),
        )
        if fixed.status != "sat":
          raise RuntimeError(
            "normalized joint MILP found witnesses but fixed-codebook "
            "coefficient recovery failed: " + fixed.message
          )
        coefficients = _integerize(fixed.coefficients)
        verified, message, _witnesses = (
          verify_existential_modular_multiplication_qubo(
            solver.problem, coefficients, 0
          )
        )
        if not verified:
          raise RuntimeError(
            "rational reconstruction of normalized solution failed: "
            + message
          )
        status = "sat"
        completed += 1
    if args.checkpoint is not None:
      _save(args.checkpoint, payload())
    print(json.dumps({
      "status": status,
      "iterations": completed,
      "normalized_margin": normalized_margin,
      "selected_options": list(selected_options),
      "coefficients": list(coefficients),
    }), flush=True)
    return

  if args.joint_milp_bound is not None:
    try:
      selected, _result = solver.bounded_joint_milp(
        args.joint_milp_bound, args.timeout
      )
    except TimeoutError:
      selected = None
      status = "timeout"
    else:
      if selected is None:
        status = "bounded-unsat"
      else:
        exact = direct_codebook_modular_multiplication_qubo(
          solver.problem, solver.complete_codebook(selected)
        )
        if exact.status != "sat":
          raise RuntimeError(
            "bounded joint MILP found witnesses but exact recovery failed: "
            + exact.message
          )
        coefficients = exact.coefficients
        status = "sat"
        completed += 1
    if args.checkpoint is not None:
      _save(args.checkpoint, payload())
    print(json.dumps({
      "status": status,
      "iterations": completed,
      "coefficients": list(coefficients),
    }), flush=True)
    return

  master = (
    IncrementalSatComplementMaster(
      solver, solver.clauses, backend=args.sat_backend
    )
    if args.master == "sat" else None
  )
  theory = (
    PersistentGurobiComplementTheory(
      solver,
      threads=args.threads,
      soft_memory_limit_gb=args.soft_memory_limit_gb,
      initial_global_rows=args.theory_initial_rows,
      separation_batch=args.theory_separation_batch,
    )
    if args.theory_backend == "gurobi" else None
  )

  for offset in range(args.iterations):
    remaining = None if deadline is None else deadline - time.monotonic()
    if remaining is not None and remaining <= 0:
      status = "timeout"
      break
    try:
      selected = (
        master.solve()
        if master is not None else solver.solve_master(completed, remaining)
      )
    except TimeoutError:
      status = "timeout"
      break
    if selected is None:
      status = "heuristic-unsat" if heuristic_clauses else "unsat"
      break
    codebook = solver.complete_codebook(selected)
    trade = find_disjoint_cycle_trade(
      solver.problem, codebook, cycle_lengths=(2,)
    )
    trade_kind = "two_cycle"
    if trade is None and not args.no_balanced_coordinate_flip:
      trade = find_balanced_coordinate_flip_trade(
        solver.problem, codebook,
        half_sizes=tuple(args.balanced_flip_half_sizes),
      )
      trade_kind = (
        "balanced_coordinate_flip_h"
        f"{len(trade.zero_rows) // 2}" if trade is not None else
        "balanced_coordinate_flip"
      )
    if trade is None:
      trade = find_disjoint_subcube_trade(solver.problem, codebook)
      trade_kind = "subcube"
    if trade is None:
      trade = find_disjoint_cycle_trade(
        solver.problem, codebook, cycle_lengths=(3,)
      )
      trade_kind = "three_cycle"
    if trade is not None:
      group_for_zero_row = {}
      for group, (semantic, option) in enumerate(zip(
          solver.group_semantics, selected
      )):
        row = codebook[semantic]
        group_for_zero_row[row] = group
        complement_semantic = (
          (-semantic[0]) % solver.modulus,
          (-semantic[1]) % solver.modulus,
        )
        group_for_zero_row[codebook[complement_semantic]] = group
      trade_groups = tuple(sorted({
        group_for_zero_row[tuple(row)] for row in trade.zero_rows
      }))
      clause = tuple(
        selected[group] for group in trade_groups
        if len(solver.domains[group]) > 1
      )
      solver.clauses.append(clause)
      clause_kinds.append(trade_kind)
      if master is not None:
        master.add_nogood(clause)
      completed += 1
      trade_clauses += 1
      trade_kind_counts[trade_kind] = trade_kind_counts.get(trade_kind, 0) + 1
      if args.progress_every and completed % args.progress_every == 0:
        print(json.dumps({
          "iteration": completed,
          "trade": trade_kind,
          "core": len(trade_groups),
          "clause": len(clause),
          "clauses": len(solver.clauses),
        }), flush=True)
      if not clause:
        status = "unsat"
        break
      if (
          args.checkpoint is not None
          and args.checkpoint_every
          and completed % args.checkpoint_every == 0
      ):
        _save(args.checkpoint, payload())
      continue
    certify_this_clause = (
      (completed + 1) % args.exact_certificate_every == 0
    )
    if theory is None:
      support = solver.farkas_support(selected)
    else:
      theory_status, theory_result = theory.check(selected, remaining)
      if theory_status == "timeout":
        status = "timeout"
        break
      if theory_status == "sat":
        support = None
      elif theory_status == "numerical":
        support = solver.farkas_support(selected)
      else:
        support = tuple(theory_result)
        trial = tuple(selected[index] for index in support)
        # Floating dual supports are exactified on the configured audit
        # cadence.  Between audits they are discovery heuristics: this can
        # weaken completeness but cannot create an unverified SAT result.
        if (
            not support
            or (
              certify_this_clause
              and solver.primal(trial).status != 2
            )
        ):
          support = solver.farkas_support(selected)
    if support is None:
      learned = None
    else:
      shrink_this_clause = (
        args.shrink_farkas
        or (
          args.shrink_farkas_every
          and (completed + 1) % args.shrink_farkas_every == 0
        )
      )
      if not shrink_this_clause:
        core = tuple(support)
      elif theory is None:
        core = solver.shrink_core(selected, support)
      else:
        core = theory.shrink_support(selected, support, remaining)
        exact_options = tuple(selected[index] for index in core)
        if (
            certify_this_clause
            and solver.primal(exact_options).status != 2
        ):
          core = solver.shrink_core(selected, support)
      core_options = tuple(selected[index] for index in core)
      learned = (
        solver.exact_farkas_clause(core_options)
        if certify_this_clause else
        (tuple(
          option for option in core_options
          if len(solver.domains[solver.group_for_option[option]]) > 1
        ), None)
      )
    if learned is None:
      codebook = solver.complete_codebook(selected)
      exact = direct_codebook_modular_multiplication_qubo(
        solver.problem, codebook
      )
      if exact.status != "sat":
        raise RuntimeError(
          "zero-field LP was feasible but exact coefficient recovery failed: "
          + exact.message
        )
      verified, message, _witnesses = (
        verify_existential_modular_multiplication_qubo(
          solver.problem, exact.coefficients, 0
        )
      )
      if not verified:
        raise RuntimeError(message)
      coefficients = exact.coefficients
      status = "sat"
      completed += 1
      break
    clause, certificate = learned
    solver.clauses.append(clause)
    clause_kinds.append(
      "exact_farkas" if certificate is not None else "heuristic_farkas"
    )
    if master is not None:
      master.add_nogood(clause)
    if certificate is None:
      heuristic_clauses += 1
    else:
      certificates.append(certificate)
    completed += 1
    if args.progress_every and completed % args.progress_every == 0:
      print(json.dumps({
        "iteration": completed,
        "clause": len(clause),
        "certified": certificate is not None,
        "lower_rows": (
          len(certificate["lower_rows"]) if certificate is not None else None
        ),
        "contradiction": (
          str(Fraction(*certificate["contradiction"]))
          if certificate is not None else None
        ),
      }), flush=True)
    if not clause:
      status = "heuristic-unsat" if heuristic_clauses else "unsat"
      break
    if (
        args.checkpoint is not None
        and args.checkpoint_every
        and completed % args.checkpoint_every == 0
    ):
      _save(args.checkpoint, payload())

  if args.checkpoint is not None:
    _save(args.checkpoint, payload())
  if master is not None:
    master.delete()
  if theory is not None:
    theory.delete()
  print(json.dumps({
    "status": status,
    "iterations": completed,
    "clauses": len(solver.clauses),
    "certificates": len(certificates),
    "heuristic_clauses": heuristic_clauses,
    "trade_clauses": trade_clauses,
    "trade_kind_counts": trade_kind_counts,
    "balanced_coordinate_flip_enabled": (
      not args.no_balanced_coordinate_flip
    ),
    "balanced_flip_half_sizes": list(args.balanced_flip_half_sizes),
    "elapsed_seconds": round(time.monotonic() - process_started, 6),
    "loop_seconds": round(time.monotonic() - loop_started, 6),
    "coefficients": list(coefficients),
  }), flush=True)


if __name__ == "__main__":
  main()
