"""Composable Boolean multiplication interfaces and SAT/LP tile synthesis.

For a fixed-width multiplicand, unsigned multiplication is a finite-state
transducer.  A block transition is

``A * B + carry_in = Y + 2**block_bits * carry_out``.

The carry representation may depend on ``A`` but is shared by every block.
This module can synthesize that representation with SAT while a persistent
Gurobi LP searches for one ideal quadratic transition tile.  Infeasible LPs
produce exact Farkas certificates which are translated into forbidden
row-legality patterns and learned by SAT.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import itertools
import math
import time
from typing import Iterable, Mapping, Sequence


__all__ = [
  "MultiplicationCarryInterface",
  "MultiplicationStateCodeConflict",
  "MultiplicationTileSynthesisResult",
  "make_multiplication_carry_interface_relation",
  "qubo_energy",
  "synthesize_multiplication_carry_tile",
  "verify_multiplication_tile",
]


def _integer_bits(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> shift) & 1 for shift in reversed(range(width)))


def _bits_integer(bits: Sequence[int | bool]) -> int:
  value = 0
  for bit in bits:
    value = (value << 1) | int(bit)
  return value


@dataclass(frozen=True)
class MultiplicationCarryInterface:
  """Boolean relation for one fixed-width multiplication block.

  The callable layout is ``A, B, Y, S_in, S_out``.  Integer fields are
  big-endian within the field; composed blocks are processed least-significant
  block first.  Invalid state codes are false rows, rather than don't-cares.
  """

  factor_bits: int
  block_bits: int
  state_bits: int
  state_codes: tuple[tuple[int, ...], ...]

  @property
  def n(self) -> int:
    return self.factor_bits + 2 * self.block_bits + 2 * self.state_bits

  @property
  def arity(self) -> int:
    return self.n

  def valid_carries(self, multiplicand: int) -> range:
    if not 0 <= multiplicand < 1 << self.factor_bits:
      raise ValueError("multiplicand does not fit the interface width")
    return range(max(1, multiplicand))

  def encode_carry(self, multiplicand: int, carry: int) -> int:
    if carry not in self.valid_carries(multiplicand):
      raise ValueError("carry is outside the multiplicand-dependent domain")
    return self.state_codes[multiplicand][carry]

  def decode_carry(self, multiplicand: int, state: int) -> int | None:
    self.valid_carries(multiplicand)
    if not 0 <= state < 1 << self.state_bits:
      return None
    try:
      return self.state_codes[multiplicand].index(state)
    except ValueError:
      return None

  def transition(
      self, multiplicand: int, multiplier_block: int, carry_in: int
  ) -> tuple[int, int]:
    if carry_in not in self.valid_carries(multiplicand):
      raise ValueError("incoming carry is outside the valid state domain")
    if not 0 <= multiplier_block < 1 << self.block_bits:
      raise ValueError("multiplier block does not fit the interface width")
    total = multiplicand * multiplier_block + carry_in
    output_block = total & ((1 << self.block_bits) - 1)
    carry_out = total >> self.block_bits
    if carry_out not in self.valid_carries(multiplicand):
      raise AssertionError("multiplication escaped its bounded carry domain")
    return output_block, carry_out

  def transition_bits(
      self, multiplicand: int, multiplier_block: int, carry_in: int
  ) -> tuple[int, ...]:
    output_block, carry_out = self.transition(
      multiplicand, multiplier_block, carry_in
    )
    return (
      *_integer_bits(multiplicand, self.factor_bits),
      *_integer_bits(multiplier_block, self.block_bits),
      *_integer_bits(output_block, self.block_bits),
      *_integer_bits(
        self.encode_carry(multiplicand, carry_in), self.state_bits
      ),
      *_integer_bits(
        self.encode_carry(multiplicand, carry_out), self.state_bits
      ),
    )

  def transition_rows(self) -> tuple[int, ...]:
    return tuple(
      _bits_integer(self.transition_bits(multiplicand, block, carry))
      for multiplicand in range(1 << self.factor_bits)
      for carry in self.valid_carries(multiplicand)
      for block in range(1 << self.block_bits)
    )

  def transitions(self) -> Iterable[tuple[int, int, int, int, int]]:
    for multiplicand in range(1 << self.factor_bits):
      for carry_in in self.valid_carries(multiplicand):
        for multiplier_block in range(1 << self.block_bits):
          output_block, carry_out = self.transition(
            multiplicand, multiplier_block, carry_in
          )
          yield (
            multiplicand,
            multiplier_block,
            output_block,
            carry_in,
            carry_out,
          )

  def __call__(self, *values: int | bool) -> bool:
    if len(values) != self.n:
      raise TypeError(
        f"carry interface expects {self.n} bits, got {len(values)}"
      )
    start = 0

    def take(width: int) -> int:
      nonlocal start
      value = _bits_integer(values[start:start + width])
      start += width
      return value

    multiplicand = take(self.factor_bits)
    multiplier_block = take(self.block_bits)
    output_block = take(self.block_bits)
    state_in = take(self.state_bits)
    state_out = take(self.state_bits)
    carry_in = self.decode_carry(multiplicand, state_in)
    carry_out = self.decode_carry(multiplicand, state_out)
    return (
      carry_in is not None
      and carry_out is not None
      and multiplicand * multiplier_block + carry_in
      == output_block + (1 << self.block_bits) * carry_out
    )


def make_multiplication_carry_interface_relation(
    factor_bits: int,
    block_bits: int = 1,
    *,
    state_encoding: Mapping[tuple[int, int], int] | None = None,
    state_bits: int | None = None,
) -> MultiplicationCarryInterface:
  """Return a composable fixed-width multiplication-block relation.

  ``state_encoding`` must define every valid ``(multiplicand, carry)`` pair.
  Codes may be reused between multiplicands but must be injective for one
  fixed multiplicand.  With no mapping, the arithmetic carry is used directly.
  """
  if not isinstance(factor_bits, int) or factor_bits <= 0:
    raise ValueError("factor_bits must be a positive integer")
  if not isinstance(block_bits, int) or block_bits <= 0:
    raise ValueError("block_bits must be a positive integer")
  required = {
    (multiplicand, carry)
    for multiplicand in range(1 << factor_bits)
    for carry in range(max(1, multiplicand))
  }
  if state_encoding is None:
    encoding = {pair: pair[1] for pair in required}
    if state_bits is None:
      maximum_state_count = (1 << factor_bits) - 1
      state_bits = (maximum_state_count - 1).bit_length()
  else:
    encoding = dict(state_encoding)
    if set(encoding) != required:
      missing = len(required - set(encoding))
      extra = len(set(encoding) - required)
      raise ValueError(
        "state_encoding must define exactly every valid pair; "
        f"missing={missing}, extra={extra}"
      )
    if state_bits is None:
      if any(not isinstance(code, int) or code < 0 for code in encoding.values()):
        raise ValueError("state codes must be nonnegative integers")
      state_bits = max(encoding.values(), default=0).bit_length()
  if not isinstance(state_bits, int) or state_bits < 0:
    raise ValueError("state_bits must be a nonnegative integer")
  if any(
      not isinstance(code, int) or not 0 <= code < 1 << state_bits
      for code in encoding.values()
  ):
    raise ValueError("a state code does not fit in state_bits")

  state_codes = []
  for multiplicand in range(1 << factor_bits):
    codes = tuple(
      encoding[multiplicand, carry]
      for carry in range(max(1, multiplicand))
    )
    if len(set(codes)) != len(codes):
      raise ValueError("state codes must be injective for each multiplicand")
    state_codes.append(codes)
  return MultiplicationCarryInterface(
    factor_bits=factor_bits,
    block_bits=block_bits,
    state_bits=state_bits,
    state_codes=tuple(state_codes),
  )


def _qubo_features(n: int):
  import numpy as np

  rows = np.arange(1 << n, dtype=np.uint64)
  bits = np.column_stack([
    (rows >> np.uint64(n - 1 - bit)) & np.uint64(1)
    for bit in range(n)
  ]).astype(float)
  columns = [np.ones(1 << n, dtype=float)]
  columns.extend(bits[:, bit] for bit in range(n))
  columns.extend(
    bits[:, first] * bits[:, second]
    for first in range(n)
    for second in range(first + 1, n)
  )
  return np.column_stack(columns)


def qubo_energy(
    coefficients: Sequence[int | float], values: Sequence[int | bool]
) -> float:
  """Evaluate coefficients ordered as constant, linear, then pair terms."""
  n = len(values)
  expected = 1 + n + n * (n - 1) // 2
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients")
  energy = float(coefficients[0])
  position = 1
  for value in values:
    energy += float(coefficients[position]) * int(value)
    position += 1
  for first in range(n):
    for second in range(first + 1, n):
      energy += (
        float(coefficients[position])
        * int(values[first])
        * int(values[second])
      )
      position += 1
  return energy


@dataclass(frozen=True)
class MultiplicationStateCodeConflict:
  """A sound SAT lemma obtained from an exact LP certificate.

  ``choices`` is the older partial-code nogood representation.  The stronger
  representation records a Farkas status pattern: every ``legal_row`` was a
  zero equality and every ``false_row`` supplied a positive-margin inequality.
  The same contradiction survives while those row statuses stay unchanged,
  so SAT must make some legal row false or some false row legal.
  """

  choices: tuple[tuple[int, int, int], ...] = ()
  legal_rows: tuple[int, ...] = ()
  false_rows: tuple[int, ...] = ()


@dataclass(frozen=True)
class MultiplicationTileSynthesisResult:
  status: str
  factor_bits: int
  block_bits: int
  state_bits: int
  state_encoding: tuple[tuple[int, int, int], ...] = ()
  coefficients: tuple[float, ...] | None = None
  conflicts: tuple[MultiplicationStateCodeConflict, ...] = ()
  sat_iterations: int = 0
  lp_checks: int = 0
  elapsed_seconds: float = 0.0
  minimum_false_energy: float | None = None
  maximum_zero_error: float | None = None
  message: str = ""

  def encoding_dict(self) -> dict[tuple[int, int], int]:
    return {
      (multiplicand, carry): code
      for multiplicand, carry, code in self.state_encoding
    }


class _StateCodeSat:
  def __init__(
      self,
      factor_bits: int,
      block_bits: int,
      state_bits: int,
      conflicts: Sequence[MultiplicationStateCodeConflict],
      solver_name: str,
  ) -> None:
    try:
      from pysat.solvers import Solver
    except ImportError as error:
      raise RuntimeError(
        "state-code synthesis requires python-sat (the PySAT package)"
      ) from error
    self.factor_bits = factor_bits
    self.block_bits = block_bits
    self.state_bits = state_bits
    self.code_count = 1 << state_bits
    self.pairs = tuple(
      (multiplicand, carry)
      for multiplicand in range(1 << factor_bits)
      for carry in range(max(1, multiplicand))
    )
    self.positions = {pair: index for index, pair in enumerate(self.pairs)}
    self.solver = Solver(name=solver_name)
    self.next_variable = len(self.pairs) * self.code_count + 1
    self.row_legal_variables: dict[int, int] = {}
    self.code_bit_variables: dict[tuple[tuple[int, int], int], int] = {}

    for pair in self.pairs:
      variables = [self.variable(pair, code) for code in range(self.code_count)]
      self.solver.add_clause(variables)
      for first, second in itertools.combinations(variables, 2):
        self.solver.add_clause([-first, -second])
    for multiplicand in range(1 << factor_bits):
      carries = tuple(range(max(1, multiplicand)))
      for first, second in itertools.combinations(carries, 2):
        for code in range(self.code_count):
          self.solver.add_clause([
            -self.variable((multiplicand, first), code),
            -self.variable((multiplicand, second), code),
          ])

    # Global complementation of each state bit preserves quadratic degree.
    self.solver.add_clause([self.variable((0, 0), 0)])
    self._add_bit_permutation_symmetry()
    for conflict in conflicts:
      self.add_conflict(conflict)

    preferred = [
      self.variable(pair, pair[1])
      for pair in self.pairs
      if pair[1] < self.code_count
    ]
    try:
      self.solver.set_phases(preferred)
    except (AttributeError, NotImplementedError):
      pass

  def variable(self, pair: tuple[int, int], code: int) -> int:
    return self.positions[pair] * self.code_count + code + 1

  def new_variable(self) -> int:
    variable = self.next_variable
    self.next_variable += 1
    return variable

  def code_bit_variable(self, pair: tuple[int, int], bit: int) -> int:
    key = (pair, bit)
    if key in self.code_bit_variables:
      return self.code_bit_variables[key]
    variable = self.new_variable()
    allowed = [
      self.variable(pair, code)
      for code in range(self.code_count)
      if (code >> bit) & 1
    ]
    for code_variable in allowed:
      self.solver.add_clause([-code_variable, variable])
    self.solver.add_clause([-variable, *allowed])
    self.code_bit_variables[key] = variable
    return variable

  def _equivalence_variable(self, first: int, second: int) -> int:
    equivalent = self.new_variable()
    self.solver.add_clause([-equivalent, -first, second])
    self.solver.add_clause([-equivalent, first, -second])
    self.solver.add_clause([equivalent, first, second])
    self.solver.add_clause([equivalent, -first, -second])
    return equivalent

  def _and_variable(self, first: int, second: int) -> int:
    conjunction = self.new_variable()
    self.solver.add_clause([-conjunction, first])
    self.solver.add_clause([-conjunction, second])
    self.solver.add_clause([conjunction, -first, -second])
    return conjunction

  def _add_bit_permutation_symmetry(self) -> None:
    """Lexicographically order state-bit truth columns.

    Permuting the state coordinates preserves quadratic representability.
    Ordering their complete codebook columns removes up to ``state_bits!``
    equivalent SAT models without restricting the arithmetic state language.
    """
    for first_bit in range(self.state_bits - 1):
      second_bit = first_bit + 1
      prefix_equal = None
      for position, pair in enumerate(self.pairs):
        first = self.code_bit_variable(pair, first_bit)
        second = self.code_bit_variable(pair, second_bit)
        if prefix_equal is None:
          self.solver.add_clause([-first, second])
        else:
          self.solver.add_clause([-prefix_equal, -first, second])
        if position + 1 < len(self.pairs):
          equivalent = self._equivalence_variable(first, second)
          prefix_equal = (
            equivalent
            if prefix_equal is None
            else self._and_variable(prefix_equal, equivalent)
          )

  def row_legal_variable(self, row: int) -> int:
    """Return a Tseitin variable exactly channelled to row legality."""
    if row in self.row_legal_variables:
      return self.row_legal_variables[row]
    n = self.factor_bits + 2 * self.block_bits + 2 * self.state_bits
    if not 0 <= row < 1 << n:
      raise ValueError("Farkas conflict row is outside the tile cube")
    multiplicand, block, output, state_in, state_out = _row_fields(
      row, self.factor_bits, self.block_bits, self.state_bits
    )
    terms = []
    for carry_in in range(max(1, multiplicand)):
      total = multiplicand * block + carry_in
      if total & ((1 << self.block_bits) - 1) != output:
        continue
      carry_out = total >> self.block_bits
      if carry_out >= max(1, multiplicand):
        continue
      incoming = self.variable((multiplicand, carry_in), state_in)
      outgoing = self.variable((multiplicand, carry_out), state_out)
      if incoming == outgoing:
        terms.append(incoming)
        continue
      conjunction = self.new_variable()
      self.solver.add_clause([-conjunction, incoming])
      self.solver.add_clause([-conjunction, outgoing])
      self.solver.add_clause([conjunction, -incoming, -outgoing])
      terms.append(conjunction)
    legal = self.new_variable()
    if not terms:
      self.solver.add_clause([-legal])
    else:
      for term in terms:
        self.solver.add_clause([-term, legal])
      self.solver.add_clause([-legal, *terms])
    self.row_legal_variables[row] = legal
    return legal

  def add_conflict(self, conflict: MultiplicationStateCodeConflict) -> None:
    if conflict.choices and (conflict.legal_rows or conflict.false_rows):
      raise ValueError("a conflict cannot mix code choices and row statuses")
    clause = []
    for multiplicand, carry, code in conflict.choices:
      pair = (multiplicand, carry)
      if pair not in self.positions or not 0 <= code < self.code_count:
        raise ValueError("initial state-code conflict is outside the model")
      clause.append(-self.variable(pair, code))
    clause.extend(
      -self.row_legal_variable(row) for row in conflict.legal_rows
    )
    clause.extend(
      self.row_legal_variable(row) for row in conflict.false_rows
    )
    self.solver.add_clause(clause)

  def solve(self) -> dict[tuple[int, int], int] | None:
    if not self.solver.solve():
      return None
    positive = {literal for literal in self.solver.get_model() if literal > 0}
    return {
      pair: next(
        code for code in range(self.code_count)
        if self.variable(pair, code) in positive
      )
      for pair in self.pairs
    }

  def close(self) -> None:
    self.solver.delete()


class _GurobiTileLP:
  def __init__(self, factor_bits: int, block_bits: int, state_bits: int) -> None:
    try:
      import gurobipy as gp
    except ImportError as error:
      raise RuntimeError(
        "Gurobi tile synthesis requires gurobipy on PYTHONPATH"
      ) from error
    import numpy as np

    self.gp = gp
    self.n = factor_bits + 2 * block_bits + 2 * state_bits
    self.features = _qubo_features(self.n)
    self.row_count, self.coefficient_count = self.features.shape
    self.model = gp.Model("multiplication_carry_tile")
    self.model.Params.OutputFlag = 0
    self.model.Params.Method = 1
    self.model.Params.DualReductions = 0
    self.model.Params.InfUnbdInfo = 1
    self.coefficients = self.model.addMVar(
      self.coefficient_count,
      lb=-gp.GRB.INFINITY,
      name="coefficient",
    )
    self.lower = self.model.addMConstr(
      self.features,
      self.coefficients,
      ">",
      np.ones(self.row_count),
      name="lower",
    )
    self.upper = self.model.addMConstr(
      self.features,
      self.coefficients,
      "<",
      np.full(self.row_count, gp.GRB.INFINITY),
      name="zero",
    )
    self.model.setObjective(0.0)
    self.model.update()

  def _exact_farkas_support(
      self, legal, lower_dual, upper_dual
  ) -> tuple[tuple[int, ...], tuple[int, ...]] | None:
    """Rationally certify a numerical Gurobi Farkas ray.

    Gurobi uses nonpositive multipliers for ``>=`` rows and nonnegative
    multipliers for ``<=`` rows.  The weighted feature sum must vanish and the
    weighted right-hand side must be strictly negative.  Only after checking
    both identities over the integers do we emit a SAT conflict.
    """
    active = []
    for kind, duals in (("lower", lower_dual), ("upper", upper_dual)):
      for row in (duals != 0.0).nonzero()[0].tolist():
        if kind == "upper" and not legal[row]:
          # This row has an infinite RHS and must be absent from a finite ray.
          return None
        active.append((kind, row, float(duals[row])))
    if not active:
      return None

    # The basic dual ray normally has one-dimensional exact nullspace.  Its
    # floating entries need not resemble small rationals, so reconstruct the
    # ray from the 0/1 feature matrix itself: fix its largest numerical entry
    # to one and solve the resulting square-rank system over Fraction.
    count = len(active)
    normalization = max(range(count), key=lambda index: abs(active[index][2]))
    equations = [
      [
        *(Fraction(int(self.features[row, column])) for _kind, row, _ in active),
        Fraction(0),
      ]
      for column in range(self.coefficient_count)
    ]
    normalized = [Fraction(0)] * (count + 1)
    normalized[normalization] = Fraction(1)
    normalized[-1] = Fraction(1)
    equations.append(normalized)

    pivot_row = 0
    pivots = []
    for column in range(count):
      selected = next(
        (
          row for row in range(pivot_row, len(equations))
          if equations[row][column]
        ),
        None,
      )
      if selected is None:
        continue
      equations[pivot_row], equations[selected] = (
        equations[selected], equations[pivot_row]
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
            for value, basis in zip(
              equations[row], equations[pivot_row]
            )
          ]
      pivots.append(column)
      pivot_row += 1
    if len(pivots) != count:
      return None
    weights = [Fraction(0)] * count
    for row, column in reversed(tuple(enumerate(pivots))):
      weights[column] = equations[row][-1] - sum(
        equations[row][later] * weights[later]
        for later in range(column + 1, count)
      )
    if not all(
        weight <= 0 if kind == "lower" else weight >= 0
        for weight, (kind, _row, _approximate) in zip(weights, active)
    ):
      # The chosen normalization can reverse the complete ray.
      weights = [-weight for weight in weights]
    if not all(
        weight <= 0 if kind == "lower" else weight >= 0
        for weight, (kind, _row, _approximate) in zip(weights, active)
    ):
      return None
    moments = [Fraction(0)] * self.coefficient_count
    rhs = Fraction(0)
    for weight, (kind, row, _approximate) in zip(weights, active):
      for column, feature in enumerate(self.features[row]):
        moments[column] += weight * int(feature)
      if kind == "lower" and not legal[row]:
        rhs += weight
    if any(moments) or rhs >= 0:
      return None
    false_rows = tuple(sorted(set(
      row
      for weight, (kind, row, _approximate) in zip(weights, active)
      if weight and kind == "lower" and not legal[row]
    )))
    legal_rows = tuple(sorted(set(
      row
      for weight, (kind, row, _approximate) in zip(weights, active)
      if weight and kind == "upper" and legal[row]
    )))
    if not false_rows or not legal_rows:
      return None
    return false_rows, legal_rows

  def check(
      self,
      interface: MultiplicationCarryInterface,
      timeout: float | None,
  ) -> tuple[
      str,
      tuple[float, ...] | None,
      tuple[tuple[int, ...], tuple[int, ...]],
      str,
  ]:
    import numpy as np

    legal = np.zeros(self.row_count, dtype=bool)
    legal[list(interface.transition_rows())] = True
    self.lower.RHS = np.where(legal, 0.0, 1.0)
    self.upper.RHS = np.where(legal, 0.0, self.gp.GRB.INFINITY)
    if timeout is not None:
      self.model.Params.TimeLimit = max(0.001, timeout)
    self.model.optimize()
    if self.model.Status == self.gp.GRB.OPTIMAL:
      return (
        "sat",
        tuple(float(value) for value in self.coefficients.X),
        ((), ()),
        "",
      )
    if self.model.Status == self.gp.GRB.INFEASIBLE:
      lower_dual = np.asarray(self.lower.FarkasDual)
      upper_dual = np.asarray(self.upper.FarkasDual)
      support = self._exact_farkas_support(
        legal, lower_dual, upper_dual
      )
      if support is None:
        return (
          "unknown",
          None,
          ((), ()),
          "could not reconstruct the Farkas ray over the integers",
        )
      return "unsat", None, support, ""
    if self.model.Status == self.gp.GRB.TIME_LIMIT:
      return "unknown", None, ((), ()), "Gurobi time limit reached"
    return (
      "unknown",
      None,
      ((), ()),
      f"Gurobi stopped with status {self.model.Status}",
    )

  def close(self) -> None:
    self.model.dispose()


def _row_fields(
    row: int, factor_bits: int, block_bits: int, state_bits: int
) -> tuple[int, int, int, int, int]:
  widths = (factor_bits, block_bits, block_bits, state_bits, state_bits)
  values = []
  remaining = sum(widths)
  for width in widths:
    remaining -= width
    values.append((row >> remaining) & ((1 << width) - 1))
  return tuple(values)  # type: ignore[return-value]


def verify_multiplication_tile(
    interface: MultiplicationCarryInterface,
    coefficients: Sequence[int | float],
    *,
    tolerance: float = 1e-7,
) -> tuple[bool, float, float]:
  """Exhaustively verify nonnegativity, zero rows, and the false-row gap."""
  legal = set(interface.transition_rows())
  minimum_false = math.inf
  maximum_zero_error = 0.0
  valid = True
  for row, values in enumerate(
      itertools.product((0, 1), repeat=interface.n)
  ):
    energy = qubo_energy(coefficients, values)
    if row in legal:
      maximum_zero_error = max(maximum_zero_error, abs(energy))
      valid &= abs(energy) <= tolerance
    else:
      minimum_false = min(minimum_false, energy)
      valid &= energy >= 1.0 - tolerance
  return valid, minimum_false, maximum_zero_error


def synthesize_multiplication_carry_tile(
    factor_bits: int,
    block_bits: int = 1,
    *,
    state_bits: int | None = None,
    timeout: float | None = None,
    max_iterations: int | None = None,
    initial_conflicts: Iterable[MultiplicationStateCodeConflict] = (),
    sat_solver: str = "cadical195",
) -> MultiplicationTileSynthesisResult:
  """Jointly synthesize a shared carry code and an ideal quadratic tile.

  SAT chooses one code for each ``(multiplicand, carry)`` state, with codes
  injective for every fixed multiplicand.  Gurobi checks the complete Boolean
  cube.  Each infeasible coefficient system yields an exactly reconstructed
  Farkas support.  Tseitin row-legality variables then exclude its complete
  status pattern without fixing unrelated state-code values.
  """
  if state_bits is None:
    maximum_state_count = (1 << factor_bits) - 1
    state_bits = (maximum_state_count - 1).bit_length()
  if state_bits < 0:
    raise ValueError("state_bits must be nonnegative")
  if (1 << state_bits) < (1 << factor_bits) - 1:
    return MultiplicationTileSynthesisResult(
      status="unsat",
      factor_bits=factor_bits,
      block_bits=block_bits,
      state_bits=state_bits,
      message="too few state codes for the largest multiplicand",
    )

  started = time.monotonic()
  conflicts = list(initial_conflicts)
  conflict_set = set(conflicts)
  sat = _StateCodeSat(
    factor_bits, block_bits, state_bits, conflicts, sat_solver
  )
  lp = _GurobiTileLP(factor_bits, block_bits, state_bits)
  sat_iterations = 0
  lp_checks = 0
  try:
    while max_iterations is None or sat_iterations < max_iterations:
      elapsed = time.monotonic() - started
      if timeout is not None and elapsed >= timeout:
        return MultiplicationTileSynthesisResult(
          status="unknown",
          factor_bits=factor_bits,
          block_bits=block_bits,
          state_bits=state_bits,
          conflicts=tuple(conflicts),
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          elapsed_seconds=elapsed,
          message="timeout",
        )
      encoding = sat.solve()
      sat_iterations += 1
      if encoding is None:
        return MultiplicationTileSynthesisResult(
          status="unsat",
          factor_bits=factor_bits,
          block_bits=block_bits,
          state_bits=state_bits,
          conflicts=tuple(conflicts),
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          elapsed_seconds=time.monotonic() - started,
          message="all shared state encodings excluded",
        )
      interface = make_multiplication_carry_interface_relation(
        factor_bits,
        block_bits,
        state_encoding=encoding,
        state_bits=state_bits,
      )
      remaining = None
      if timeout is not None:
        remaining = timeout - (time.monotonic() - started)
      status, coefficients, support, message = lp.check(interface, remaining)
      lp_checks += 1
      # A long-lived dual-simplex basis can occasionally return a numerically
      # awkward ray even though another ray of the same infeasible system is
      # small and exactly reconstructible.  Rebuilding the LP changes only the
      # discovered certificate, never the feasibility question.
      if (
          status == "unknown"
          and message == "could not reconstruct the Farkas ray over the integers"
      ):
        lp.close()
        lp = _GurobiTileLP(factor_bits, block_bits, state_bits)
        if timeout is not None:
          remaining = timeout - (time.monotonic() - started)
        status, coefficients, support, message = lp.check(interface, remaining)
        lp_checks += 1
      if status == "sat" and coefficients is not None:
        valid, minimum_false, maximum_zero_error = verify_multiplication_tile(
          interface, coefficients
        )
        if not valid:
          return MultiplicationTileSynthesisResult(
            status="unknown",
            factor_bits=factor_bits,
            block_bits=block_bits,
            state_bits=state_bits,
            state_encoding=tuple(
              (multiplicand, carry, code)
              for (multiplicand, carry), code in sorted(encoding.items())
            ),
            coefficients=coefficients,
            conflicts=tuple(conflicts),
            sat_iterations=sat_iterations,
            lp_checks=lp_checks,
            elapsed_seconds=time.monotonic() - started,
            minimum_false_energy=minimum_false,
            maximum_zero_error=maximum_zero_error,
            message="floating-point solution failed exhaustive validation",
          )
        return MultiplicationTileSynthesisResult(
          status="sat",
          factor_bits=factor_bits,
          block_bits=block_bits,
          state_bits=state_bits,
          state_encoding=tuple(
            (multiplicand, carry, code)
            for (multiplicand, carry), code in sorted(encoding.items())
          ),
          coefficients=coefficients,
          conflicts=tuple(conflicts),
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          elapsed_seconds=time.monotonic() - started,
          minimum_false_energy=minimum_false,
          maximum_zero_error=maximum_zero_error,
          message="shared state code and ideal tile found",
        )
      if status == "unknown":
        return MultiplicationTileSynthesisResult(
          status="unknown",
          factor_bits=factor_bits,
          block_bits=block_bits,
          state_bits=state_bits,
          state_encoding=tuple(
            (multiplicand, carry, code)
            for (multiplicand, carry), code in sorted(encoding.items())
          ),
          conflicts=tuple(conflicts),
          sat_iterations=sat_iterations,
          lp_checks=lp_checks,
          elapsed_seconds=time.monotonic() - started,
          message=message,
        )
      false_rows, legal_rows = support
      conflict = MultiplicationStateCodeConflict(
        legal_rows=legal_rows,
        false_rows=false_rows,
      )
      if conflict in conflict_set:
        # Defensive fallback: a full candidate nogood must be new because SAT
        # just returned this model.
        conflict = MultiplicationStateCodeConflict(
          choices=tuple(
            (multiplicand, carry, code)
            for (multiplicand, carry), code in sorted(encoding.items())
          )
        )
      conflict_set.add(conflict)
      conflicts.append(conflict)
      sat.add_conflict(conflict)

    return MultiplicationTileSynthesisResult(
      status="unknown",
      factor_bits=factor_bits,
      block_bits=block_bits,
      state_bits=state_bits,
      conflicts=tuple(conflicts),
      sat_iterations=sat_iterations,
      lp_checks=lp_checks,
      elapsed_seconds=time.monotonic() - started,
      message="maximum iterations reached",
    )
  finally:
    sat.close()
    lp.close()


# Preserve the independent SAT/LP ideal-QUBO synthesis API that previously
# occupied this module.  The research bundle's multiplication carry compiler
# is the primary implementation here; these re-exports keep existing callers
# source-compatible without mixing the two implementations internally.
from . import bool_qubo_synthesis as _bool_qubo_synthesis
from .bool_qubo_synthesis import *

__all__ += _bool_qubo_synthesis.__all__
