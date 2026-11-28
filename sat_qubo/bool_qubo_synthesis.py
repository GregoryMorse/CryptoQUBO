"""Boolean-function structure and SAT-guided ideal-QUBO synthesis.

The synthesis problem separates exactly into two layers.  For every satisfying
truth-table row ``x``, the Boolean layer chooses one auxiliary assignment
``w[x]``.  Once those witnesses are fixed, a coefficient vector ``c`` is
feasible precisely when the following *linear* system is feasible::

    q_c(x, a) >= 1                 if f(x) is false
    q_c(x, a) >= 0                 otherwise
    q_c(x, w[x]) == 0              if f(x) is true

for every auxiliary assignment ``a``.  ``q_c`` is quadratic, but evaluation at
a fixed Boolean point is linear in ``c``.  :func:`sat_ideal_qubo_encoding`
uses a SAT solver for the witness bits and HiGHS LP for this theory check.  An
infeasible LP is reduced to a subset of witness equalities and learned by SAT as
the clause ``OR(w[x] != chosen[x])``.

This is an exact DPLL(T)/CEGIS decomposition, not a heuristic relaxation.  Its
explicit lifted-cube system has ``2**(n + nsubs)`` rows.  That is exponential in
the compact arity, but polynomial in an already-explicit ``2**n`` truth table
when ``nsubs = O(n)``.  Avoiding the auxiliary-cube enumeration in general
would require a succinct certificate that a QUBO is nonnegative at every
Boolean point, a coNP-complete verification problem.

The older experimental hypercube/core routines formerly embedded in
``factoring_qubo.py`` remain below the SAT/LP implementation so that none of the
ongoing enumeration work is discarded.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import functools
import itertools
import math
import time
from typing import Callable, Iterable, Mapping, Sequence

from .qubo_encoding import (
  anf_to_formula,
  check_encoding,
  check_minterms,
  fraction_free_gaussian_elim,
  gen_anf,
  get_nary_func,
  ilp_ideal_qubo_encoding,
  nary_func_to_num,
  num_func_to_formula,
)


__all__ = [
  "SatEncodingEstimate",
  "SatQuboResult",
  "WitnessConflict",
  "estimate_pure_sat_encoding",
  "find_sat_qubo_encoding",
  "sat_ideal_qubo_encoding",
  "witness_cnf_to_dimacs",
  # Legacy Boolean-hypercube experiments moved from factoring_qubo.py.
  "get_subsets_with_k_bits",
  "lex_sort_func",
  "remove_fixed_alias",
  "disp_mterms",
  "all_bases",
  "is_qubo_unencodable",
  "is_qubo_unencodable_reduce",
  "is_qubo_unencodable_core",
  "draw_unsolvable_core",
  "gen_cnf_system",
  "shuffle_coeffs",
  "do_get_qubo_unenc_solve",
  "get_qubo_unenc_solve",
  "num_bool_func",
  "partition",
  "partition_lin",
  "get_num_p_equiv_bool_func",
  "mobius",
  "get_num_equiv_bool_func",
  "get_num_self_comp_bool_func",
  "get_num_nondegen_bool_func",
  "num_func_to_pop_sort_num_func",
  "check_all_minterms",
]


@dataclass(frozen=True)
class WitnessConflict:
  """A theory lemma forbidding a simultaneous set of witness choices.

  ``choices`` contains ``(truth_table_row, auxiliary_label)`` pairs.  The
  corresponding SAT clause is the disjunction of all bit mismatches from those
  labels.
  """

  choices: tuple[tuple[int, int], ...]

  def as_clause(
      self, row_positions: Mapping[int, int], nsubs: int
  ) -> tuple[int, ...]:
    clause = []
    for row, label in self.choices:
      row_position = row_positions[row]
      for bit in range(nsubs):
        variable = row_position * nsubs + bit + 1
        clause.append(variable if not (label >> bit) & 1 else -variable)
    return tuple(clause)


@dataclass(frozen=True)
class SatEncodingEstimate:
  """Conservative dimensions for an explicit pure-SAT bit-blast."""

  original_rows: int
  lifted_rows: int
  coefficient_count: int
  coefficient_bits: int
  witness_variables: int
  coefficient_variables: int


@dataclass
class SatQuboResult:
  """Result and diagnostics from SAT-guided QUBO synthesis."""

  status: str
  n: int
  nsubs: int
  coefficients: tuple[int | float, ...] | None = None
  coefficients_integral: bool | None = None
  substitutions: tuple[int, ...] | None = None
  witnesses: dict[int, int] | None = None
  conflicts: tuple[WitnessConflict, ...] = ()
  cnf: tuple[tuple[int, ...], ...] = ()
  sat_variables: int = 0
  sat_iterations: int = 0
  lp_checks: int = 0
  elapsed_seconds: float = 0.0
  message: str = ""


def estimate_pure_sat_encoding(
    n: int, nsubs: int, satisfying_rows: int | None = None
) -> SatEncodingEstimate:
  """Estimate a direct coefficient-and-witness SAT encoding.

  For ``k = n + nsubs`` there are ``D = 1 + k + binom(k, 2)``
  coefficients.  A basic feasible rational solution of the fixed-witness
  0/1 linear system has polynomial encoding length.  Cramer's rule and
  Hadamard's inequality give the conservative ``O(D log D)`` bit bound used
  here.  A bit-vector SAT circuit can therefore represent the complete problem
  with polynomial size in the *lifted truth table*.  This function reports
  dimensions; it deliberately does not build the much less practical adder
  circuit.
  """
  if n < 0 or nsubs < 0:
    raise ValueError("n and nsubs must be nonnegative")
  original_rows = 1 << n
  if satisfying_rows is None:
    satisfying_rows = original_rows
  if not 0 <= satisfying_rows <= original_rows:
    raise ValueError("satisfying_rows is outside the truth table")
  k = n + nsubs
  coefficient_count = 1 + k + k * (k - 1) // 2
  coefficient_bits = max(
    2, math.ceil(coefficient_count * math.log2(max(2, coefficient_count)) / 2) + 2
  )
  return SatEncodingEstimate(
    original_rows=original_rows,
    lifted_rows=1 << k,
    coefficient_count=coefficient_count,
    coefficient_bits=coefficient_bits,
    witness_variables=satisfying_rows * nsubs,
    coefficient_variables=coefficient_count * coefficient_bits,
  )


def _sub_bits(label: int, nsubs: int) -> tuple[int, ...]:
  return tuple((label >> bit) & 1 for bit in range(nsubs))


def _qubo_features(
    x: Sequence[int], auxiliary: Sequence[int]
) -> tuple[int, ...]:
  """Return features in the coefficient order used by ``check_encoding``."""
  n, nsubs = len(x), len(auxiliary)
  return (
    *x,
    *(x[i] * x[j] for i in range(n) for j in range(i + 1, n)),
    *(x[i] * auxiliary[j] for j in range(nsubs) for i in range(n)),
    *auxiliary,
    *(
      auxiliary[i] * auxiliary[j]
      for i in range(nsubs)
      for j in range(i + 1, nsubs)
    ),
    1,
  )


class _FixedWitnessLP:
  """Reusable universal inequalities with replaceable witness equalities."""

  def __init__(self, values: Sequence[bool | None], n: int, nsubs: int):
    import numpy as np

    self.values = tuple(values)
    self.n = n
    self.nsubs = nsubs
    self.inputs = tuple(itertools.product((0, 1), repeat=n))
    self.auxiliary = tuple(_sub_bits(label, nsubs) for label in range(1 << nsubs))
    features = [
      _qubo_features(x, auxiliary)
      for x in self.inputs
      for auxiliary in self.auxiliary
    ]
    self.features = np.asarray(features, dtype=np.float64).reshape(
      len(self.inputs), len(self.auxiliary), -1
    )
    self.coefficient_count = self.features.shape[2]
    self.A_ub = -self.features.reshape(-1, self.coefficient_count)
    self.b_ub = np.asarray(
      [
        -1.0 if value is False else 0.0
        for value in self.values
        for _ in self.auxiliary
      ]
    )

  def solve(
      self,
      witnesses: Mapping[int, int],
      *,
      integer: bool = False,
      coefficient_bound: int | None = None,
  ):
    import numpy as np
    from scipy.optimize import linprog

    A_eq = np.asarray(
      [self.features[row, label] for row, label in witnesses.items()],
      dtype=np.float64,
    )
    bounds = (
      [(-coefficient_bound, coefficient_bound)] * self.coefficient_count
      if coefficient_bound is not None
      else [(None, None)] * self.coefficient_count
    )
    return linprog(
      np.zeros(self.coefficient_count),
      A_ub=self.A_ub,
      b_ub=self.b_ub,
      A_eq=A_eq if len(A_eq) else None,
      b_eq=np.zeros(len(A_eq)) if len(A_eq) else None,
      bounds=bounds,
      method="highs",
      integrality=np.ones(self.coefficient_count) if integer else None,
      options={"mip_rel_gap": 0.0} if integer else None,
    )

  def validate(
      self,
      coefficients: Sequence[int | float],
      witnesses: Mapping[int, int],
      tolerance: float = 1e-8,
  ) -> bool:
    import numpy as np

    coefficients = np.asarray(coefficients)
    energies = self.features @ coefficients
    for row, value in enumerate(self.values):
      if value is False:
        if np.min(energies[row]) < 1 - tolerance:
          return False
      elif np.min(energies[row]) < -tolerance:
        return False
    return all(
      abs(float(energies[row, label])) <= tolerance
      for row, label in witnesses.items()
    )


def _integerize_lp_solution(
    lp: _FixedWitnessLP,
    solution: Sequence[float],
    witnesses: Mapping[int, int],
    max_denominator: int,
) -> tuple[int, ...] | None:
  fractions = [
    Fraction(float(value)).limit_denominator(max_denominator)
    for value in solution
  ]
  denominator = math.lcm(*(value.denominator for value in fractions))
  coefficients = [
    value.numerator * (denominator // value.denominator) for value in fractions
  ]
  divisor = math.gcd(*coefficients)
  if divisor:
    coefficients = [value // divisor for value in coefficients]
  result = tuple(coefficients)
  return result if lp.validate(result, witnesses, tolerance=0.0) else None


def _dpll_solve(
    clauses: Sequence[Sequence[int]], num_variables: int
) -> list[bool] | None:
  """Small dependency-free SAT fallback; production runs should use PySAT."""
  clauses = tuple(tuple(clause) for clause in clauses)

  def propagate(assignment: dict[int, bool]) -> dict[int, bool] | None:
    while True:
      unit = None
      polarities: dict[int, int] = {}
      for clause in clauses:
        unassigned = []
        clause_true = False
        for literal in clause:
          variable = abs(literal)
          if variable in assignment:
            if assignment[variable] == (literal > 0):
              clause_true = True
              break
          else:
            unassigned.append(literal)
            polarities[variable] = polarities.get(variable, 0) | (1 if literal > 0 else 2)
        if clause_true:
          continue
        if not unassigned:
          return None
        if len(unassigned) == 1:
          unit = unassigned[0]
          break
      if unit is not None:
        variable, value = abs(unit), unit > 0
        if variable in assignment and assignment[variable] != value:
          return None
        assignment[variable] = value
        continue
      pure = next(
        ((variable, mask == 1) for variable, mask in polarities.items() if mask != 3),
        None,
      )
      if pure is None:
        return assignment
      assignment[pure[0]] = pure[1]

  def search(assignment: dict[int, bool]) -> dict[int, bool] | None:
    assignment = propagate(dict(assignment))
    if assignment is None:
      return None
    if len(assignment) == num_variables:
      return assignment
    counts = [0] * (num_variables + 1)
    for clause in clauses:
      if any(
          abs(literal) in assignment
          and assignment[abs(literal)] == (literal > 0)
          for literal in clause
      ):
        continue
      for literal in clause:
        if abs(literal) not in assignment:
          counts[abs(literal)] += 1
    variable = max(
      (variable for variable in range(1, num_variables + 1) if variable not in assignment),
      key=lambda candidate: counts[candidate],
    )
    for value in (False, True):
      candidate = dict(assignment)
      candidate[variable] = value
      result = search(candidate)
      if result is not None:
        return result
    return None

  model = search({})
  if model is None:
    return None
  return [False] + [model.get(variable, False) for variable in range(1, num_variables + 1)]


class _SatLayer:
  def __init__(self, clauses: Iterable[Sequence[int]], num_variables: int):
    self.num_variables = num_variables
    self.clauses = [tuple(clause) for clause in clauses]
    self.solver = None
    try:
      from pysat.solvers import Solver
    except (ImportError, ModuleNotFoundError):
      return
    self.solver = Solver(name="glucose421", bootstrap_with=self.clauses)

  def add_clause(self, clause: Sequence[int]) -> None:
    clause = tuple(clause)
    self.clauses.append(clause)
    if self.solver is not None:
      self.solver.add_clause(clause)

  def solve(self) -> list[bool] | None:
    if self.solver is None:
      return _dpll_solve(self.clauses, self.num_variables)
    if not self.solver.solve():
      return None
    raw_model = self.solver.get_model()
    values = [False] * (self.num_variables + 1)
    for literal in raw_model:
      if abs(literal) <= self.num_variables:
        values[abs(literal)] = literal > 0
    return values

  def close(self) -> None:
    if self.solver is not None:
      self.solver.delete()


def _minimize_witness_conflict(
    lp: _FixedWitnessLP,
    witnesses: Mapping[int, int],
    deadline: float | None,
) -> tuple[tuple[tuple[int, int], ...], int]:
  """Use a Farkas certificate, then deletion-minimize its equality support."""
  import numpy as np
  from scipy.optimize import linprog

  all_choices = list(witnesses.items())
  witness_features = np.asarray(
    [lp.features[row, label] for row, label in all_choices], dtype=np.float64
  )
  # For A c <= b, E c == 0, infeasibility is certified by
  # A.T y + E.T z == 0, y >= 0, b.T y < 0.  Here b is -1 exactly
  # on false lifted rows, so scale the certificate to (-b).T y == 1.
  universal_count = len(lp.b_ub)
  witness_count = len(all_choices)
  dual_equalities = np.block([
    [lp.A_ub.T, witness_features.T, -witness_features.T],
    [(-lp.b_ub)[None, :], np.zeros((1, 2 * witness_count))],
  ])
  dual_objective = np.concatenate([
    np.zeros(universal_count),
    np.ones(2 * witness_count),
  ])
  certificate = linprog(
    dual_objective,
    A_eq=dual_equalities,
    b_eq=np.concatenate([np.zeros(lp.coefficient_count), [1.0]]),
    bounds=[(0, None)] * (universal_count + 2 * witness_count),
    method="highs",
  )
  checks = 1
  core = all_choices
  if certificate.success:
    positive = certificate.x[universal_count : universal_count + witness_count]
    negative = certificate.x[universal_count + witness_count :]
    certified = [
      choice
      for choice, multiplier in zip(all_choices, positive - negative)
      if abs(multiplier) > 1e-8
    ]
    # Guard the logical clause against numerical support truncation.
    if certified:
      check = lp.solve(dict(certified))
      checks += 1
      if check.status == 2:
        core = certified
  index = 0
  while index < len(core):
    if deadline is not None and time.monotonic() >= deadline:
      break
    trial = dict(core[:index] + core[index + 1 :])
    result = lp.solve(trial)
    checks += 1
    if result.status == 2:
      core.pop(index)
    elif result.success:
      index += 1
    else:
      # Preserve correctness on a numerical/solver failure by retaining the
      # equality instead of pretending that the smaller set is infeasible.
      index += 1
  return tuple(sorted(core)), checks


def _result(
    start: float,
    *,
    status: str,
    n: int,
    nsubs: int,
    conflicts: Sequence[WitnessConflict],
    clauses: Sequence[Sequence[int]],
    sat_variables: int,
    sat_iterations: int,
    lp_checks: int,
    **kwargs,
) -> SatQuboResult:
  return SatQuboResult(
    status=status,
    n=n,
    nsubs=nsubs,
    conflicts=tuple(conflicts),
    cnf=tuple(tuple(clause) for clause in clauses),
    sat_variables=sat_variables,
    sat_iterations=sat_iterations,
    lp_checks=lp_checks,
    elapsed_seconds=time.monotonic() - start,
    **kwargs,
  )


def sat_ideal_qubo_encoding(
    f: Callable[..., bool | int | None],
    n: int,
    nsubs: int,
    *,
    timeout: float | None = None,
    max_sat_iterations: int | None = None,
    minimize_conflicts: bool = True,
    integer_coefficients: bool = True,
    max_denominator: int = 1_000_000,
    max_integer_bound: int = 1 << 16,
    fix_complement_symmetry: bool = True,
) -> SatQuboResult:
  """Find an ideal QUBO by SAT witness search plus coefficient LP.

  ``f(x) is True`` requires a nonnegative QUBO with at least one zero over the
  auxiliary assignments.  ``False`` requires energy at least one everywhere;
  ``None`` is a don't-care row that is only required to remain nonnegative.

  The returned substitution masks use the same truth-table bit numbering as
  :func:`get_nary_func`.  Values on false/don't-care rows are set to zero because
  they cannot affect ideal-encoding validity.
  """
  if n < 0 or nsubs < 0:
    raise ValueError("n and nsubs must be nonnegative")
  if timeout is not None and timeout <= 0:
    raise ValueError("timeout must be positive")
  start = time.monotonic()
  deadline = None if timeout is None else start + timeout
  inputs = tuple(itertools.product((0, 1), repeat=n))
  values = tuple(None if (value := f(*x)) is None else bool(value) for x in inputs)
  satisfying_rows = tuple(row for row, value in enumerate(values) if value is True)
  row_positions = {row: position for position, row in enumerate(satisfying_rows)}
  sat_variables = len(satisfying_rows) * nsubs
  base_clauses: list[tuple[int, ...]] = []
  if fix_complement_symmetry and satisfying_rows:
    # Complementing any auxiliary variable preserves degree and feasibility, so
    # the first satisfying row may be fixed to the all-zero witness.
    base_clauses.extend((-bit - 1,) for bit in range(nsubs))
  sat = _SatLayer(base_clauses, sat_variables)
  lp = _FixedWitnessLP(values, n, nsubs)
  conflicts: list[WitnessConflict] = []
  sat_iterations = 0
  lp_checks = 0
  try:
    while max_sat_iterations is None or sat_iterations < max_sat_iterations:
      if deadline is not None and time.monotonic() >= deadline:
        return _result(
          start,
          status="unknown",
          n=n,
          nsubs=nsubs,
          conflicts=conflicts,
          clauses=sat.clauses,
          sat_variables=sat_variables,
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          message="timeout",
        )
      model = sat.solve()
      sat_iterations += 1
      if model is None:
        return _result(
          start,
          status="unsat",
          n=n,
          nsubs=nsubs,
          conflicts=conflicts,
          clauses=sat.clauses,
          sat_variables=sat_variables,
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          message="the learned witness CNF is unsatisfiable",
        )
      witnesses = {
        row: sum(
          int(model[position * nsubs + bit + 1]) << bit
          for bit in range(nsubs)
        )
        for position, row in enumerate(satisfying_rows)
      }
      linear_result = lp.solve(witnesses)
      lp_checks += 1
      if linear_result.success:
        coefficients: tuple[int | float, ...] = tuple(float(x) for x in linear_result.x)
        coefficients_integral = False
        if integer_coefficients:
          exact = _integerize_lp_solution(
            lp, linear_result.x, witnesses, max_denominator
          )
          bound = max(8, 2 * lp.coefficient_count)
          while exact is None and bound <= max_integer_bound:
            integer_result = lp.solve(
              witnesses, integer=True, coefficient_bound=bound
            )
            lp_checks += 1
            if integer_result.success:
              candidate = tuple(int(round(x)) for x in integer_result.x)
              if lp.validate(candidate, witnesses, tolerance=0.0):
                exact = candidate
                break
            elif integer_result.status not in (2,):
              break
            bound *= 2
          if exact is not None:
            coefficients = exact
            coefficients_integral = True
        if not lp.validate(coefficients, witnesses):
          return _result(
            start,
            status="unknown",
            n=n,
            nsubs=nsubs,
            conflicts=conflicts,
            clauses=sat.clauses,
            sat_variables=sat_variables,
            sat_iterations=sat_iterations,
            lp_checks=lp_checks,
            message="the coefficient solver returned an invalid numerical solution",
          )
        substitutions = tuple(
          sum(
            1 << row
            for row, label in witnesses.items()
            if (label >> bit) & 1
          )
          for bit in range(nsubs)
        )
        return _result(
          start,
          status="sat",
          n=n,
          nsubs=nsubs,
          coefficients=coefficients,
          coefficients_integral=coefficients_integral,
          substitutions=substitutions,
          witnesses=witnesses,
          conflicts=conflicts,
          clauses=sat.clauses,
          sat_variables=sat_variables,
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
        )
      if linear_result.status != 2:
        return _result(
          start,
          status="unknown",
          n=n,
          nsubs=nsubs,
          conflicts=conflicts,
          clauses=sat.clauses,
          sat_variables=sat_variables,
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          message=f"LP solver stopped with status {linear_result.status}: {linear_result.message}",
        )
      if minimize_conflicts:
        choices, checks = _minimize_witness_conflict(lp, witnesses, deadline)
        lp_checks += checks
      else:
        choices = tuple(sorted(witnesses.items()))
      conflict = WitnessConflict(choices)
      clause = conflict.as_clause(row_positions, nsubs)
      conflicts.append(conflict)
      sat.add_clause(clause)
    return _result(
      start,
      status="unknown",
      n=n,
      nsubs=nsubs,
      conflicts=conflicts,
      clauses=sat.clauses,
      sat_variables=sat_variables,
      sat_iterations=sat_iterations,
      lp_checks=lp_checks,
      message="maximum SAT iterations reached",
    )
  finally:
    sat.close()


def find_sat_qubo_encoding(
    f: Callable[..., bool | int | None],
    n: int,
    max_nsubs: int,
    **kwargs,
) -> SatQuboResult:
  """Return the first encoding found while increasing the auxiliary count."""
  if max_nsubs < 0:
    raise ValueError("max_nsubs must be nonnegative")
  total_start = time.monotonic()
  timeout = kwargs.pop("timeout", None)
  for nsubs in range(max_nsubs + 1):
    remaining = None
    if timeout is not None:
      remaining = timeout - (time.monotonic() - total_start)
      if remaining <= 0:
        return SatQuboResult(
          status="unknown",
          n=n,
          nsubs=nsubs,
          elapsed_seconds=time.monotonic() - total_start,
          message="timeout",
        )
    result = sat_ideal_qubo_encoding(
      f, n, nsubs, timeout=remaining, **kwargs
    )
    if result.status != "unsat":
      result.elapsed_seconds = time.monotonic() - total_start
      return result
  result.elapsed_seconds = time.monotonic() - total_start
  result.message = f"no encoding with at most {max_nsubs} auxiliary variables"
  return result


def witness_cnf_to_dimacs(result: SatQuboResult) -> str:
  """Serialize the accumulated witness clauses for an external SAT solver."""
  lines = [f"p cnf {result.sat_variables} {len(result.cnf)}"]
  lines.extend(" ".join(map(str, clause)) + " 0" for clause in result.cnf)
  return "\n".join(lines) + "\n"


def get_subsets_with_k_bits(value, k):
    import itertools
    # Find the indices of the bits set to 1
    bit_indices = [i for i in range(value.bit_length()) if (value >> i) & 1]
    
    # Generate all combinations of k indices
    subsets = []
    for combo in itertools.combinations(bit_indices, k):
        # Convert the indices back to a value
        subset_value = sum(1 << i for i in combo)
        subsets.append(subset_value)
    
    return subsets
def lex_sort_func(f, n):
  import itertools
  truth_table = [x for x in itertools.product((0, 1), repeat=n) if f(*x)]
  if len(truth_table) == 0: return f
  truth_cols = list(zip(*truth_table))
  perm = list(sorted(range(n), key=lambda x: truth_cols[x]))
  if perm == list(range(n)): return f
  rev_perm = {perm[x]: x for x in range(n)}
  return lambda *args: f(*(args[rev_perm[i]] for i in range(n)))
def remove_fixed_alias(f, n): #remove always true/false, alias and inverse alias variables
  import itertools
  truth_table = [x for x in itertools.product((0, 1), repeat=n) if f(*x)]
  if len(truth_table) == 0: return f, n
  truth_cols = list(zip(*truth_table))
  removeidxs = {}
  for i in range(n):
    if all(x for x in truth_cols[i]): removeidxs[i] = lambda x: 1
    elif all(1-x for x in truth_cols[i]): removeidxs[i] = lambda x: 0
  for i in range(n):
    for j in range(i+1, n):
      if j in removeidxs: continue
      if all(x==y for x, y in zip(truth_cols[i], truth_cols[j])): removeidxs[j] = lambda x, i=i: removeidxs[i](x) if i in removeidxs else x[idxs[i]]
      elif all(x==1-y for x, y in zip(truth_cols[i], truth_cols[j])): removeidxs[j] = lambda x, i=i: 1-(removeidxs[i](x) if i in removeidxs else x[idxs[i]])
  if len(removeidxs) == 0: return f, n
  idxs = {x: j for j, x in enumerate(sorted(set(range(n))-set(removeidxs)))}
  return lambda *args: f(*(removeidxs[i](args) if i in removeidxs else args[idxs[i]] for i in range(n))), n-len(removeidxs)
def disp_mterms(num, n):
  import itertools
  return [x+tuple(x[j]*x[k] for j in range(n) for k in range(j+1, n)) for i, x in enumerate(itertools.product((0,1), repeat=n)) if (1<<i)&num]
@lru_cache(None)
def all_bases(n):
  import itertools
  def get_row(i, x):
    return tuple(-1 if q==i and y==x else 1+len(x)*(len(x)-3)//2 if q==0 else 1 if len(y)==2 and set(y).issubset(set(x)) else 2-len(x) if len(y)==1 and set(y).issubset(set(x)) else 0 for q in range(n+1) for y in itertools.combinations(range(n), q))
  lbls = [tuple(1 if z in y else 0 for z in range(n)) for q in range(n+1) for y in itertools.combinations(range(n), q)]
  lbls = [sum(z<<(n-1-i) for i, z in enumerate(x)) for x in lbls]
  rows = [get_row(i, x) for i in range(3, n+1) for x in itertools.combinations(range(n), i)]
  def lineqs(x): return [sum(col) for col in zip(*([xc*c for c in row] for xc, row in zip(x, rows)))]
  def checkpos(x, isneg=False): return sum(1 for xc in x if (xc < 0 if isneg else xc > 0))
  found = set()
  print(lbls, rows)
  for numnegs in range(1, (1<<n)-n*(n+1)//2-1):
    for negpos in itertools.combinations(range((1<<n)-n*(n+1)//2-1), numnegs):
      for z in itertools.product(*(range(0, 3, 1) if not x in negpos else range(-1, -3, -1) for x in range((1<<n)-n*(n+1)//2-1))):
        lz = lineqs(z)
        if checkpos(lz)==n+1: # and checkpos(lz, True)==(1<<n)-n-1:
          s = sum(1<<lbls[i] for i, x in enumerate(lz) if x > 0)
          if not s in found:
            f = get_nary_func(s, n)
            if not is_qubo_unencodable_reduce(f, n):
              found.add(s)
              assert ilp_ideal_qubo_encoding(f, n, [[]], nomin=True) == [None]
              print(s, z, lz)
  base = {x: [(sum([1<<sum(1<<z for z in comb[3:]), *(1<<sum(1<<z for z in y+comb[3:]) for y in itertools.combinations(comb[:3], 2))]),
        sum([1<<sum(1<<z for z in comb), *(1<<sum(1<<z for z in y+comb[3:]) for y in itertools.combinations(comb[:3], 1))]))
         for comb in itertools.combinations(range(n), x)] for x in range(3, n+1)}
  def transform_cube(x, n, newcolf):
    return sum(1<<((newcolf(z)<<n)|i) for i, z in enumerate(itertools.product((0, 1), repeat=n)) if (1<<i)&x)
  def merge_terms(xm, ym, bitcounts=(0, 0, 2, 2)):
    t = set()
    for x, y in itertools.product(xm, ym):
      if (x[0] & y[0]) != 0 and (x[1] & y[1]) != 0 and ((x[0] & y[1]).bit_count(), (x[1] & y[0]).bit_count(), (x[0] & y[0]).bit_count(), (x[1] & y[1]).bit_count()) == bitcounts:
        t.add((x[0]&(x[0]^y[0])|y[1]&(x[1]^y[1]), y[0]&(x[0]^y[0])|x[1]&(x[1]^y[1])))
      if (x[0] & y[1]) != 0 and (x[1] & y[0]) != 0 and ((x[0] & y[0]).bit_count(), (x[1] & y[1]).bit_count(), (x[0] & y[1]).bit_count(), (x[1] & y[0]).bit_count()) == bitcounts:
        t.add((x[0]&(x[0]^y[1])|y[0]&(x[1]^y[0]), y[1]&(x[0]^y[1])|x[1]&(x[1]^y[0])))
    return t  
  allcubes = {(0x69, 0x96)}
  for i in range(3, n):
    allcubes = [tuple(nary_func_to_num(lambda *args: args[j]==g(args[:j]+args[j+1:]) and get_nary_func(q, i)(*args[:j], *args[j+1:]), i+1) for q in z)
                for j in range(i+1) for z in allcubes for g in (lambda x: 0, lambda x: 1, *(lambda x,k=k: x[k] for k in range(i)), *(lambda x,k=k: 1-x[k] for k in range(i)))]
    allcubes = {x for x in allcubes if not (x[1], x[0]) in allcubes}
    #assert all(ilp_ideal_qubo_encoding(get_nary_func(q, i+1), i+1, [[]], nomin=True) == [None] for x in allcubes for q in x)
  minset, minterms = set(), []
  for cubes in itertools.combinations(allcubes, n-2):
    t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), ((cube,) for cube in cubes))
    #t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
    t = {x for term in t for x in term}
    #assert all(ilp_ideal_qubo_encoding(get_nary_func(q, n), n, [[]], nomin=True) == [None] for q in t)
    if len(t) != 0 and len(t-minset)!=0: minset |= t; minterms.append(cubes)
  print(minset)
  #print(minset)
  #if n == 5: print([x.bit_count() for x in minset])
  return minset  
  if n == 4:
    minset, minterms = set(), []
    for i in range(1, 5+1):
      for j in range(1, 5+1):
        for ts1 in itertools.combinations(((4, 0), (3, 0), (3, 1), (3, 2), (3, 3)), i):
          for termset1 in itertools.permutations(ts1):
            for ts2 in itertools.combinations(((4, 0), (3, 0), (3, 1), (3, 2), (3, 3)), j):
              for termset2 in itertools.permutations(ts2):
                t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), [functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in (termset1, termset2)])
                t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
                if len(t) != 0 and len(t&minset)==0: minset |= t; minterms.append((termset1, termset2))
                #if len(t) != 0: print(t, termset1, termset2)
    allterms = set()
    for terms in ((((4, 0),), ((3, 1), (3, 2)),), #only need one of two from the first two here
                  (((4, 0),), ((4, 0), (3, 1), (3, 0), (3, 2))), (((3, 0),), ((4, 0), (3, 1), (3, 0), (3, 2)))):
      print([functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in terms])
      t = functools.reduce(functools.partial(merge_terms, bitcounts=(1, 1, 1, 1)), [functools.reduce(merge_terms, ((base[i][j],) for i, j in term)) for term in terms])
      t = {nary_func_to_num(lex_sort_func(get_nary_func(x, n), n), n) for term in t for x in term}
      print(t, terms)
      allterms |= t
    print(allterms)
    if any(term&num==term for term in allterms) and num!=0xFFFF: return True
  return any((x&num==x or y&num==y) and (x|y)&num!=(x|y) for z in base for x,y in base[z])
  if n == 3: #unsolvable symmetric core
    return (any(all(f(*x) for x in itertools.product((0, 1), repeat=n) if sum(x) in pop) for pop in ({0, 2}, {1, 3}))
            and not all(f(*x) for x in itertools.product((0, 1), repeat=n)))          
  return False  
def is_qubo_unencodable(f, n): return is_qubo_unencodable_core(f, n) #is_qubo_unencodable_core(*remove_fixed_alias(lex_sort_func(f, n), n))
def is_qubo_unencodable_reduce(f, n):
  return any(is_qubo_unencodable_core(lambda *x, colidx=colidx: f(*x[:colidx], 1, *x[colidx:]), n-1) or
        is_qubo_unencodable_core(lambda *x, colidx=colidx: f(*x[:colidx], 0, *x[colidx:]), n-1) or
        any(is_qubo_unencodable_core(lambda *x, colidx=colidx, aliasidx=aliasidx: f(*x[:colidx], x[aliasidx-1], *x[colidx:]), n-1) for aliasidx in range(colidx+1, n)) or
        any(is_qubo_unencodable_core(lambda *x, colidx=colidx, aliasidx=aliasidx: f(*x[:colidx], 1-x[aliasidx-1], *x[colidx:]), n-1) for aliasidx in range(colidx+1, n)) for colidx in range(n))

def is_qubo_unencodable_core(f, n):
  import itertools
  if n <= 2: return False
  #if 3 or less minterms remain, should also return false
  if is_qubo_unencodable_reduce(f, n): return True
  #Boolean hypercube: (0, 1)**n and looking for any pattern of 1, -1, -1, 1, -1, 1, 1, -1 which simplifies to starting pairs of 1, -1, -1, 1
  num = nary_func_to_num(f, n)
  return num != (1<<(1<<n))-1 and any(x&num==x for x in all_bases(n))
  """
  for swapidx in range(n):
    for i in range(1<<(1<<(n+1))):
      newf = get_nary_func(i, n+1)
      bad = False
      for colidx in range(n):
         bad |= all(newf(*x) == newf(*x[:colidx], 0, *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
         bad |= all(newf(*x) == newf(*x[:colidx], 1, *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
         for j in range(colidx+1, n):
          bad |= all(newf(*x) == newf(*x[:colidx], x[j], *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
          bad |= all(newf(*x) == newf(*x[:colidx], 1-x[j], *x[colidx:]) for x in itertools.product((0, 1), repeat=n+1))
      if bad: continue
      if any(f(*x) and not newf(*x, 0) and not newf(*x, 1) or newf(*x, 0) and newf(*x, 1) for x in itertools.product((0, 1), repeat=n)): continue
      if all(newf(*x) == newf(*x[:swapidx], x[-1], *x[swapidx+1:-1], x[swapidx]) for x in itertools.product((0, 1), repeat=n+1)): #two symmetric columns
        if (all(f(*x[:swapidx], x[-1]|x[swapidx], *x[swapidx+1:-1]) or not newf(*x) for x in itertools.product((0, 1), repeat=n+1)) or
            all(f(*x[:swapidx], x[-1]&x[swapidx], *x[swapidx+1:-1]) or not newf(*x) for x in itertools.product((0, 1), repeat=n+1))):
          print(i in a, swapidx, hex(i), [x for j, x in enumerate(itertools.product((0, 1), repeat=n+1)) if i&(1<<j)])
  """
def draw_unsolvable_core():
  import matplotlib.pyplot as plt
  vertices = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]

  # Define edges (Hamming distance of 1)
  edges = [
      (v1, v2)
      for v1 in vertices
      for v2 in vertices
      if sum(a != b for a, b in zip(v1, v2)) == 1
  ]

  # Define positions for the vertices in 3D
  pos = {v: v for v in vertices}

  # Draw the graph
  fig = plt.figure(figsize=(8, 6))
  ax = fig.add_subplot(111, projection="3d")

  # Draw edges
  for edge in edges:
      x_coords, y_coords, z_coords = zip(*[pos[edge[0]], pos[edge[1]]])
      ax.plot(x_coords, y_coords, z_coords, color="black", alpha=0.7)

  # Draw nodes with labels
  for v in vertices:
      x, y, z = pos[v]
      popcount = sum(v)  # Count of 1s in the vertex
      color = "green" if popcount % 2 == 0 else "red"
      ax.scatter(x, y, z, color=color, s=100)  # Node
      ax.text(x, y, z, str(v), color=color, fontsize=10)  # Label

  # Set plot limits and labels
  ax.tick_params(axis='both', left=False, top=False, right=False, bottom=False, labelleft=False, labeltop=False, labelright=False, labelbottom=False)
  ax.set_xticks([])
  ax.set_yticks([])
  ax.set_zticks([])
  ax.grid(False)
  ax.set_xlabel("X")
  ax.set_ylabel("Y")
  ax.set_zlabel("Z")
  ax.set_title("QUBO Unsolvable Core as 3D Boolean Hypercube (0,1)^3")

  fig.savefig("qubounsolvecore.png", format='png')
  fig.savefig("qubounsolvecore.svg", format='svg')
#draw_unsolvable_core(); assert False
def gen_cnf_system(n, elim=False, cube=False):
  import itertools
  def get_row(i, x):
    if elim:
      return (tuple(1 if q==i and y==x else 0 for q in range(3) for y in itertools.combinations(range(n), q)) + 
              tuple(-1 if q==i and y==x else (-1 if len(x)==2 else 1+len(x)*(len(x)-3)//2) if q==0 else 1 if len(y)==2 and set(y).issubset(set(x)) else (len(y) if len(x)==2 else 2-len(x)) if len(y)==1 and set(y).issubset(set(x)) else 0 for q in range(n+1) for y in itertools.combinations(range(n), q)))
    elif cube:
      return (tuple(1 if q==i and y==x else 0 for q in range(3) for y in itertools.combinations(range(n), q)) + 
              tuple(0 if not set(x[3:]).issubset(set(y)) or not (set(y)-set(x[3:])).issubset(set(x[:3])) else -1 if q==i and y==x else 1 if len(y)==len(x)-3 else 1 if len(y)==len(x)-1 else -1 for q in range(n+1) for y in itertools.combinations(range(n), q)))
    else:
      return ((1,) + tuple(1 if j in x else 0 for j in range(n)) + tuple(1 if j in x and k in x else 0 for j in range(n) for k in range(j+1, n)) +
           tuple(-1 if q==i and y==x else 0 for q in range(n+1) for y in itertools.combinations(range(n), q)))
  rows = ([["\\rot{$" + z + "$}" for z in ("C",) + tuple(f"C_{j}" for j in range(n)) + tuple(f"C_{{{j}\\times {k}}}" for j in range(n) for k in range(j+1, n)) +
            tuple(f"S_{{{','.join(str(1 if z in y else 0) for z in range(n))}}}" for q in range(n+1) for y in itertools.combinations(range(n), q))]] + 
    [[str(z) for z in get_row(i, x)] for i in range(n+1) for x in itertools.combinations(range(n), i)])
  return '|' + ''.join("l" + ("|" if not cube and (i == 0 or i == n or i == n*(n+1)//2) else "") for i in range(len(rows[0])-(n*(n+1)//2+1 if cube else 0))) + "|\n" + '\\\\\n'.join(' & '.join(col[n*(n+1)//2+1:] if cube else col) for col in (rows[:1] + rows[n*(n+1)//2+2:] if cube else rows))
#print(gen_cnf_system(4), gen_cnf_system(4, elim=True), gen_cnf_system(4, cube=True)); assert False
def shuffle_coeffs(coeffres, n, nsubs):
  fincoeffs = []
  for i in range(1, n+1): fincoeffs.append(coeffres[i])
  for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
    if i < n and j < n: fincoeffs.append(coeffres[1+n+nsubs+k])
  for m in range(nsubs):
    for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
      if i < n and j == n+m: fincoeffs.append(coeffres[1+n+nsubs+k])
  for i in range(n+1, n+nsubs+1): fincoeffs.append(coeffres[i])
  for k, (i, j) in enumerate((i, j) for i in range(n+nsubs) for j in range(i+1, n+nsubs)):
    if i >= n and j >= n: fincoeffs.append(coeffres[1+n+nsubs+k])
  fincoeffs.append(coeffres[0])
  return fincoeffs  
def do_get_qubo_unenc_solve(f, n, greedy=True, mtermgroups=None, maxslack=None):
  import itertools, functools, operator
  nsubs = 0
  if greedy:
    assert mtermgroups is None #not yet implemented
    slacks = []
    num_minterms = sum(1 for x in itertools.product((0, 1), repeat=n) if f(*x))
    while True:
      if nsubs == 0:
        res = get_qubo_unenc_solve(f, n, 0, nomin=True, mtermgroups=mtermgroups)
        if not res is None: break
        nextf = f
      else:
        res = get_qubo_unenc_solve(nextf, n+nsubs-1, 1, nomin=True, maxmterms=True, mtermgroups=mtermgroups)
        slacks += [functools.reduce(operator.or_, (1<<(i>>(nsubs-1)) for i, x in enumerate(itertools.product((0, 1), repeat=n+nsubs-1)) if (1<<i) & res[1][0] == (1<<i) and nextf(*x)))]
        res = (res[0], slacks)
        #delete all mtermgroups that are decided by slack variable, and increase groups by 0, 1 for all those not decided
        #print(nsubs, num_minterms, res, len(check_minterms(shuffle_coeffs(res[0], n, nsubs), f, n, nsubs)) if not res is None else res)
        if len(check_minterms(shuffle_coeffs(res[0], n, nsubs), f, n, nsubs)) == num_minterms: break
        nextf = lambda *args, res=res: 0 if f(*args[:n])==False else (1 if all(get_nary_func(x, n)(*args[:n])==args[n+i] for i, x in enumerate(res[1])) else None)
      nsubs += 1
      if not maxslack is None and nsubs > maxslack: return None
  else:
    while True:
      res = get_qubo_unenc_solve(f, n, nsubs, nomin=True, mtermgroups=mtermgroups)
      if not res is None: break
      nsubs += 1
      if nsubs > maxslack: return None
  if not mtermgroups is None:
    solvedgroups = {mtermgroups[z] for z in mtermgroups if any(get_nary_func(x, n)(*z) for x in res[1])}
    mtermgroups = {z+s: mtermgroups[z] for z in mtermgroups if not mtermgroups[z] in solvedgroups for s in itertools.product((0, 1), repeat=nsubs)}
  print(res)
  coeffres = get_qubo_unenc_solve(lambda *args: 0 if f(*args[:n])==False else (1 if all(get_nary_func(x, n)(*args[:n])==args[n+i] for i, x in enumerate(res[1])) else None), n+nsubs, 0, mtermgroups=mtermgroups)
  fincoeffs = shuffle_coeffs(coeffres[0], n, nsubs)
  assert check_encoding(fincoeffs, f, n, nsubs)
  return fincoeffs, res[1]
def get_qubo_unenc_solve(f, n, nsubs, nomin=False, maxmterms=False, mtermgroups=None):
  import itertools
  #res = fraction_free_gaussian_elim(func_to_quadratic_matrix(lambda *x: False, n+nsubs))
  #print(res); assert False
  #3 var: [1, -1, -1, 1, -1, 1, 1, -1]
  #4 var:
  #[1, -1, -1, 1, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0, 0, 0],
  #[0, 1, 0, -1, -1, 0, 1, 0, 0, -1, 0, 1, 1, 0, -1, 0],
  #[0, 0, 1, -1, -1, 1, 0, 0, 0, 0, -1, 1, 1, -1, 0, 0],
  #[0, 0, 0, 0, -1, 1, 1, -1, 1, -1, -1, 1, 0, 0, 0, 0],
  #[0, 0, 0, 0, 0, 0, 0, 0, 1, -1, -1, 1, -1, 1, 1, -1]
  encvars = (n+nsubs)*(n+nsubs+1)//2+1
  #conds = [[(x, y) for x, y in zip(z[encvars:], itertools.product((0, 1), repeat=n+nsubs)) if x!=0] for z in res[encvars:]]
  import pulp
  from pulp import LpProblem, LpVariable, lpSum, LpStatus, value
  minterms = {i for i, x in enumerate(itertools.product((0, 1), repeat=n)) if f(*x)}
  slacks = [0 if nsubs==0 and i in minterms else LpVariable(f"c_{i}", 0, cat='Integer') for i in range(1<<(n+nsubs))]
  dontcares = {i for i, x in enumerate(itertools.product((0, 1), repeat=n)) if f(*x) is None}
  subs = {} if nsubs==0 else {x: [LpVariable(f"s_{x}_{i}", 0, 1, cat='Binary') for i in range(1<<nsubs)] for x in minterms}
  prob = LpProblem("QUBO_Slack_Encoding")
  #n-ary has n linear 1-(n-1)==2-n times, n(n-1)/2 quadratic once, 1 constant - n choose 2 + 2*(n choose 2)/n = 1-n(n-1)/2-n(2-n)=1-n(n-1+2(2-n))/2=1+n(n-3)/2
  for popcount in range(3, n+nsubs+1):
    for z in itertools.combinations(range(n+nsubs), popcount):
      zidxs = max(itertools.combinations(z, 3), key=lambda chk: sum(i>>nsubs in minterms or i>>nsubs in dontcares for i in (sum(1<<x for x in y) for j in range(4) for y in itertools.combinations(chk, j))))
      #zidxs = z[:3]
      zrem = tuple(set(z) - set(zidxs))
      prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1))
                    for i, x in (
                      (sum(1<<x for x in zrem), 1),
                      *((sum(1<<x for x in y+zrem), -1) for y in itertools.combinations(zidxs, 1)),
                      *((sum(1<<x for x in y+zrem), 1) for y in itertools.combinations(zidxs, 2)),
                      (sum(1<<x for x in z), -1)
                    )) == 0
      #prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1))
      #              for i, x in (
      #                (0, 1+popcount*(popcount-3)//2),
      #                *((1<<i, 2-popcount) for i in z),
      #                *(((1<<i)|(1<<j), 1) for i, j in itertools.combinations(z, 2)),
      #                (sum(1<<x for x in z), -1))) == 0
  #for z in res[encvars:]:
  #  prob += lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in enumerate(z[encvars:])) == 0
  notfoundmterm = {x: LpVariable(f"f_{x}", 0, 1, cat='Binary') if maxmterms else 0 for x in subs}
  M = min(1<<10, 1<<(2*(n+nsubs-1)))
  for s in subs:
    for i, x in enumerate(subs[s]):
      prob += slacks[(s<<nsubs) | i] <= x*M
    prob += lpSum(subs[s]) <= len(subs[s])-(1-notfoundmterm[s])
  if len(minterms) != 0:
    for i in range(nsubs):
      prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1) >= 1 #prevent always False
      prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1) <= 1<<len(minterms)-1 #prevent always True
      for k in range(n):
        prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1==s>>(nsubs+k)&1) <= 1<<len(minterms)-1 #prevent alias
        prob += lpSum(v for s in subs for j, v in enumerate(subs[s]) if (j>>i)&1==1-(s>>(nsubs+k)&1)) <= 1<<len(minterms)-1 #prevent anti-alias
  if not mtermgroups is None:
    mtermgroupvars = {x: [] for x in set(mtermgroups.values())}
    for i, x in enumerate(itertools.product((0, 1), repeat=n)):
      if x in mtermgroups:
        for j in range(1<<nsubs):
          v = LpVariable(f"s_{i}_{j}", 0, 1, cat='Binary')
          prob += slacks[(i<<nsubs) | j] <= v*M
          mtermgroupvars[mtermgroups[x]].append(v)
        if nsubs != 0: subs[i] = mtermgroupvars[mtermgroups[x]][-1<<nsubs:]
    for x in mtermgroupvars:
      prob += lpSum(mtermgroupvars[x]) <= len(mtermgroupvars[x])-1
  coeffs = []
  if not nomin:
    abscoeffs = [LpVariable(f"a_{i}", 0, cat='Integer') for i in range(encvars)]
    zerocoeffs = [LpVariable(f"z_{i}", 0, 1, cat='Binary') for i in range(encvars)]
  #for j, z in enumerate(res[:encvars]):
    #v = -lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in enumerate(z[encvars:]))
  for j, z in enumerate((((0, 1),), *(((0, -1), (1<<i, 1)) for i in range(n+nsubs-1,-1,-1)), *(((0, 1), (1<<i, -1), (1<<j, -1), ((1<<i) | (1<<j), 1)) for i in range(n+nsubs-1,-1,-1) for j in range(i-1,-1,-1)))):
    v = lpSum(x*(slacks[i]+(0 if i>>nsubs in minterms or i>>nsubs in dontcares else 1)) for i, x in z)
    coeffs.append(v)
    if not nomin:
      prob += abscoeffs[j] >= v
      prob += abscoeffs[j] >= -v
      prob += abscoeffs[j] <= zerocoeffs[j]*M
  if maxmterms: prob.setObjective(lpSum(notfoundmterm[x] for x in notfoundmterm))
  elif not nomin: prob.setObjective(lpSum(abscoeffs) + lpSum(zerocoeffs)*M*encvars)
  status = solve_pulp_with_gurobi_fallback(
    prob,
    msg=True,
    IntegralityFocus=1,
    MIPFocus=1 if nomin and not maxmterms else 0,
  )
  prob.sol_status
  if status == 1 or status == 0 and (not nomin or maxmterms) and not prob.objective.value() is None: 
    #print([[int(value(v)) for v in subs[s]] for s in subs], [int(value(v)) for v in slacks], [int(value(v)) for v in coeffs])
    #if not nomin: print([int(value(v)) for v in abscoeffs], [int(value(v)) for v in zerocoeffs])
    #num_minterms = sum(1 for v in slacks if int(value(v))==0)
    return ([1 if value(v) is None else int(value(v)) for v in coeffs], [sum(1<<s for s in subs if next(iter(((j>>i)&1)!=0 for j, v in enumerate(subs[s]) if int(value(v))==0), False)) for i in range(nsubs)])
  elif status == -1: return None
  else: return None # assert False, status #0 is 'Not Solved' but might contain feasible solution, need to check

  print(res, conds, [z[encvars:] for z in res[encvars:]]); assert False  
  #print([sum(x for x, y in z if not f(*y)) for z in conds])
  unencs = []
  for i in range(1<<(1<<n)):
    f = get_nary_func(i, n)
    #if any(len(set(1 if x >= 0 else -1 for x, y in z if not f(*y)))==1 for z in conds): unencs.append(i)
    test = fraction_free_gaussian_elim([[0 if f(*y) else x for x, y in zip(z[encvars:], itertools.product((0, 1), repeat=n))] for z in res[encvars:]], backsub=False)
    if any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test): unencs.append(i)
    if is_qubo_unencodable_core(f, n) != any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test):
      print(i, test, is_qubo_unencodable_core(f, n), any(len(set(1 if x >= 0 else -1 for x in z if x!=0))==1 for z in test))
    #if any(len(set(1 if x >= 0 else -1 for x, y in z if not f(*(y[comb[j]] for j in range(n)))))==1 for z in conds for comb in itertools.permutations(range(n))): unencs.append(i)
  return unencs
#print([len(get_qubo_unenc_solve(n)) for n in range(4, 6)]); assert False
def num_bool_func(n): #https://oeis.org/A000133
  return ((1<<(1<<n))+((1<<n)-1)*(1<<((1<<(n-1))+1)))//(1<<(n+1))
#def partition(n, d, depth=0):
#    if d == depth: return [[]]
#    return [item + [i] for i in range(n+1) for item in partition(n-i, d, depth=depth+1)]
#def non_neg_partition(n, d): return [[n-sum(p)] + p for p in partition(n, d-1)]
def partition(n, I=1):
    yield () if n==0 else (n,)
    for i in range(I, n//2 + 1):
        for p in partition(n-i, i):
            yield (i,) + p
def partition_lin(n, d, depth=0):
  if d == depth:
    if n==0: yield ()
  else: yield from (item + (i,) for i in range(n+1) for item in partition_lin(n-i*(depth+1), d, depth=depth+1))
def get_num_p_equiv_bool_func(n):
  import math, operator, functools
  fracs = [(1<<(sum(functools.reduce(operator.mul, (1<<math.gcd(t, li) for li in l), 1) for t in range(1, w+1))//w),
             functools.reduce(operator.mul, (j**c*math.factorial(c) for j in range(1, max(l,default=0)+1) for c in (sum(li==j for li in l),)), 1))
              for l in partition(n) for w in (math.lcm(*l),)]
  return next(iter(sum(x*(m//y) for x, y in fracs)//m//2 for m in (math.lcm(*(z for _, z in fracs)),)))
#print([get_num_p_equiv_bool_func(n) for n in range(13)]); assert False
def mobius(x):
  import math
  fs, i = {}, 2
  while i <= math.isqrt(x):
    while x % i == 0:
      fs[i], x = fs.get(i, 0) + 1, x // i
    i += 1
  if x != 1: fs[x] = 1
  return (1 if (len(fs)&1)==0 else -1) if all(fs[z]==1 for z in fs) else 0
def get_num_equiv_bool_func(n, sc=False):
  import math, operator, functools
  def e(k): return sum((1<<d)*mobius(k//d) for d in range(1, k+1) if k % d == 0)//k
  def g(two_k): return sum((1<<(d//2))*mobius(two_k//d) for d in range(1, two_k+1) if two_k % d == 0 and two_k//2 % d != 0)//two_k
  return sum(math.factorial(n)*(1<<n)//functools.reduce(operator.mul, (math.factorial(ji)*(2*(n-i))**ji for i, ji in enumerate(j)), 1)*
    sum(functools.reduce(operator.mul, (0 if sc and d&1 else 1<<x for d, x in a), 1) for a in
        ([[(1,1)]] if n==0 else functools.reduce(lambda x,y: [[(math.lcm(p,q),math.gcd(p,q)*ip*jq) for p, ip in a for q, jq in b] for a in x for b in y],
                         ([[(d, e(d)) for d in range(1, i+1) if i % d ==0],
                           [(d, g(d)) for d in range(1, 2*i+1) if 2*i % d == 0 and i % d != 0]]
                                    for i in range(1, n+1) for _ in range(j[n-i]))))) for j in partition_lin(n, n))//(math.factorial(n)*(1<<n))
#print([get_num_equiv_bool_func(n,True) for n in range(1,10)]); assert False #https://oeis.org/A000610
#print([get_num_equiv_bool_func(n) for n in range(0,10)]); assert False #https://oeis.org/A000616
#print([(get_num_equiv_bool_func(n)+get_num_equiv_bool_func(n,True))//2 for n in range(0,10)]); assert False #https://oeis.org/A000370 == (https://oeis.org/A000616 + https://oeis.org/A000610)//2
def get_num_self_comp_bool_func(n): #https://oeis.org/A001320
  return ((1<<n)-1)*(1<<((1<<(n-1))-n))
def get_num_nondegen_bool_func(n): #https://oeis.org/A000371
  import math
  return sum((-1 if (n-k)&1 else 1)*math.comb(n, k)*(1<<(1<<k)) for k in range(n+1))
#print([get_num_nondegen_bool_func(n) for n in range(8)]); assert False
#print(is_qubo_unencodable(get_nary_func(0x61281, 5), 5)); assert False
#for i in (0x10168, 0x31442, 0x80040142, 0xc0040142,    0x61281, 0x5120126, 0x5320526, 0x1904400a, 0x2c400a32): #5 var counter examples
#  print(is_qubo_unencodable(get_nary_func(i, 5), 5))
#print(do_get_qubo_unenc_solve(lambda a,b,c,d,e,f,g,h,i,j,k,l: (4*a+2*b+c)*(4*d+2*e+f)==32*g+16*h+8*i+4*j+2*k+l, 12, False)); assert False
#print(do_get_qubo_unenc_solve(lambda a,b,c,d: a|b|c|d, 4)); assert False
#print(do_get_qubo_unenc_solve(lambda a,b,c,d,e,f,g: a|b|c|d|e|f|g, 7)); assert False
#for n in range(1,5):
#  for x in range(1<<(1<<n)): print(n, x, do_get_qubo_unenc_solve(get_nary_func(x, n), n))
#  #print(sum([get_qubo_unenc_solve(get_nary_func(x, n), n, 0) for x in range(1<<(1<<n))]))
#  print(len([x for x in range(1<<(1<<n)) if is_qubo_unencodable(get_nary_func(x, n), n)]))
#assert False

def num_func_to_pop_sort_num_func(s, n):
  import itertools
  d = {sum(1<<j for j in x): i for i, x in enumerate(x for i in range(n+1) for x in itertools.combinations(range(n), i))}
  return sum(1<<d[x] for x in d if s&(1<<x))
def check_all_minterms(n):
  #[x for x in range(256) if ((x & 0x69)==0x69 or (x & 0x96)==0x96) and (x&0xFF)!=0xFF] #30 3-variable functions not encodable without slack minterms contain (sum(x) in {0,2} or sum(x) in {1,3}) and not contain sum(x) in {0,1,2,3}
  import itertools, functools, operator, random
  #res = [i for i in range(1<<(1<<n)) if ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]]
  affine5 = [0x00000000, 0x80000000, 0x80008000, 0x00808080, 0x80808080, 0x08888000, 0xaa2a2a80, 0x88080808,
             0x2888a000, 0xf7788000, 0xa8202020, 0x08880888, 0xbd686868, 0xaa808080, 0x7e686868, 0x2208a208,
             0x08888888, 0x88888888, 0xea404040, 0x2a802a80, 0x73d28c88, 0xea808080, 0xa28280a0, 0x13284c88,
             0xa2220888, 0xaae6da80, 0x58d87888, 0x8c88ac28, 0x8880f880, 0x9ee8e888, 0x4268c268, 0x16704c80,
             0x78888888, 0x4966bac0, 0x372840a0, 0x5208d288, 0x7ca00428, 0xf8880888, 0x2ec0ae40, 0xf888f888,
             0x58362ec0, 0x0eb8f6c0, 0x567cea40, 0xf8887888, 0x78887888, 0xe72890a0, 0x268cea40, 0x6248eac0]
  res = set()  
  for idxs in itertools.combinations(range(1<<n), n+1):
    break
    s = sum(1<<((1<<n)-i-1) for i in idxs)
    f = get_nary_func(s, n)
    if ilp_ideal_qubo_encoding(f, n, [[]], nomin=True) == [None]:
      if is_qubo_unencodable_reduce(f, n): continue
      res.add(s)
      print(hex(s))
      #with open("res5.txt", "w") as f:
      #  f.write(str(res))
  #assert False, res
  #for i in (0x10168, 0x31442, 0x80040142, 0xc0040142,    0x61281, 0x5120126, 0x5320526, 0x1904400a, 0x2c400a32): #range(0x80040142, 1<<(1<<n)): #for i in affine5:
  #  #i = random.randrange(0, 1<<(1<<n))
  #  #i = 0x2c400a32    
  #  if is_qubo_unencodable_core(get_nary_func(i, n), n) != (ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]):
  #    print((i, is_qubo_unencodable_core(get_nary_func(i, n), n), ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True)))
  #  #assert is_qubo_unencodable_core(get_nary_func(i, n), n) == (ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True) == [None]), (i, is_qubo_unencodable_core(get_nary_func(i, n), n), ilp_ideal_qubo_encoding(get_nary_func(i, n), n, [[]], nomin=True))
  import os
  namespace = {'res': {}}
  if os.path.exists("res.txt"):
    with open("res.txt", "r") as file:
      exec(file.read(), namespace)
  res = namespace['res']
  res=set(res); notinset=set(range((1<<(1<<n))-1))-res
  print(anf_to_formula(gen_anf(nary_func_to_num(lambda *args: sum(x<<i for i, x in enumerate(args)) in res, 1<<n), 1<<n), 1<<n)); assert False
  print(num_func_to_formula(nary_func_to_num(lambda *args: sum(x<<i for i, x in enumerate(args)) in res, 1<<n), 1<<n, to_anf=True)); assert False
  #sols = {}
  #for i in itertools.combinations(range(1<<n), 8):
  #  s = sum(1<<x for x in i)
  #  for j in itertools.combinations(range(8), 4):
  #    p = sum(1<<i[x] for x in j)
  #    if not any(x for x in notinset if x & p == p and x & s != s):
  #      if not s in sols: sols[s] = []
  #      sols[s].append(p)
  #  if s in sols: print(hex(s), len(sols[s]), sols[s])
  #assert False, len(sols)
  #s = {0xff: [105, 150], 0xf0f: [1545, 2310], 0xf00f: [24585, 36870], 0x3333: [4641, 8466],
  #    0xcc33: [18465, 33810], 0xc3c3: [17025, 33090], 0x5555: [5185, 16660], 0xaa55: [10305, 33300],
  #    0xa5a5: [9345, 33060], 0x9999: [6273, 33048], 0x6666: [9282, 16932], 0x5a5a: [6210, 16920],
  #    0x55aa: [5250, 16680], 0xaaaa: [10370, 33320], 0x3c3c: [6180, 9240], 0x33cc: [4740, 8520],
  #    0xcccc: [18564, 33864], 0xff0: [1680, 2400], 0xf0f0: [24720, 36960], 0xff00: [26880, 38400]}
  #known = [x for x in range(1<<(1<<n)) if any((x&s[v][0]==s[v][0] or x&s[v][1]==s[v][1]) and x&v!=v for v in s)]
  #print([hex(x) for x in set(res)-set(known)]); assert False
  #print(num_func_to_formula(functools.reduce(operator.or_, (1<<x for x in (set(res) - set()))), 1<<n, to_cnf=False)); assert False
  #with open("res.txt", "w") as f:
  #  f.write(str(res))
  allwts, wts = {i: 0 for i in range((1<<n)+1)}, {i: 0 for i in range((1<<n)+1)}
  for i in range(1<<(1<<n)): allwts[i.bit_count()] += 1
  for i in res: wts[i.bit_count()] += 1
  vals = []
  for comb in itertools.combinations(range(n), 3):
    for alias in (lambda x, j: not x[j], lambda x, j: x[j], #always false/true, alias and inverse aliases
                  lambda x, j: x[j]==x[comb[0]], lambda x, j: x[j]==x[comb[1]], lambda x, j: x[j]==x[comb[2]], #some ambiguous with combs
                  lambda x, j: x[j]!=x[comb[0]], lambda x, j: x[j]!=x[comb[1]], lambda x, j: x[j]!=x[comb[2]]): #some ambiguous with combs
      d = {i: 0 for i in range(n+1)}
      for i, x in enumerate(itertools.product((0, 1), repeat=n)):
        if all(alias(x, j) or j in comb for j in range(n)): d[sum(x[j] for j in comb)] |= 1<<i
      vals.append((d[0]|d[2], d[1]|d[3], functools.reduce(operator.or_, d.values())))
    for st, col, sym, jn in (((0, 2), 0, lambda x, j: x[j] == ((1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                        ((0, 2), 2, lambda x, j: x[j] == ((1-x[comb[0]])&x[comb[1]]&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((0, 2), 0, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) == 2 or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.and_),
                    ((1, 3), 0, lambda x, j: x[j] == ((1-x[comb[0]])&x[comb[1]]&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 1, lambda x, j: x[j] == (x[comb[0]]&(1-x[comb[1]])&x[comb[2]] or (1-x[comb[0]])&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 2, lambda x, j: x[j] == ((1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&x[comb[1]]&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 0, lambda x, j: x[j] == (x[comb[0]]&x[comb[1]]&x[comb[2]] or (1-x[comb[0]])&(1-x[comb[1]])&(1-x[comb[2]])), operator.or_),
                    ((1, 3), 0, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) in (1, 3) and not (1-x[comb[0]])&(1-x[comb[1]])&x[comb[2]] or x[comb[0]]&(1-x[comb[1]])&x[comb[2]]), operator.and_),
                    ((1, 3), 2, lambda x, j: x[j] == (sum((x[comb[0]], x[comb[1]], x[comb[2]])) in (1, 3) and not x[comb[0]]&(1-x[comb[1]])&(1-x[comb[2]]) or x[comb[0]]&(1-x[comb[1]])&x[comb[2]]), operator.and_)
                    ):
      z, y = 0, next(iter(set(range(n))-set(comb)))
      for i, x in enumerate(itertools.product((0, 1), repeat=n)):
        if sym(x, y) and sum(jn(x[comb[j]], x[y]) if j==col else x[comb[j]] for j in range(3)) in st: z |= 1<<i
      vals.append((z, z, (1<<(1<<n))-1))
  known = [x for x in range(1<<(1<<n)) if any((x&v[0]==v[0] or x&v[1]==v[1]) and x&v[2]!=v[2] for v in vals)]
  assert set(known)==set(res), len(known) #set(known).issubset(set(res))
  #print(num_func_to_formula(functools.reduce(operator.or_, (1<<x for x in (set(res) - set(known)))), 1<<n, to_cnf=False)); assert False
  #res=set(res); notinset=set(range((1<<(1<<n))-1))-res
  #base = {x for x in sorted(range(1<<(1<<n)), key=lambda x: x.bit_count()) if all(x&z!=x for z in notinset)}
  #base2={x for x in sorted(range(1<<(1<<n)), key=lambda x: x.bit_count()) if all(x|z!=x for z in res)}
  #{x for x in set(base) if not any(z!=x and z&x==z for z in base)}
  #{x for x in set(base2) if not any(z!=x and z|x==z for z in base2)}
  #print(res, [[z for i, z in enumerate(itertools.product((0, 1), repeat=n)) if x&(1<<i)] for x in res], allwts, wts)
#4 3-cores {38400, 26880, 17025, 10370, 18564, 9345, 36870, 6273, 5250, 24585, 4740, 2310, 1545, 24720, 1680, 33810, 8466, 33300, 16660, 150, 16920, 33048, 9240, 18465, 4641, 33060, 16932, 6180, 33320, 16680, 10305, 33090, 9282, 6210, 5185, 33864, 8520, 36960, 2400, 105}
#4 4-cores {26753, 37954, 24856, 37412, 18724, 10562, 6278, 33128, 16937, 9289, 6241, 9362, 17044, 33046, 34328, 5761}
#check_all_minterms(4); assert False
