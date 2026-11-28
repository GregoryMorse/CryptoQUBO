"""Factoring QUBOs based on multiplicative coordinates modulo a power of two.

For every odd residue modulo ``2**r`` there are unique coordinates

``x = (-1)**s * 5**e``.

This module provides an exact reference compiler for the missing interface
between ordinary binary factor bits and the exponent ``e``.  It deliberately
keeps its sum-of-squares representation factored: expanding every wide
arithmetic square into a Python ``dict`` is cubic in ``r`` terms and is not
needed to construct or verify a witness.

The reference compiler is not the hoped-for linear-auxiliary construction.
Its shrinking Hensel traces use quadratic variables.  It is a correctness
oracle and stable factoring API against which compact interface discoveries
can be tested without changing the outer construction.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable, Sequence


__all__ = [
  "PowerTwoUnitLogFactoringQubo",
  "UnitLogLiftTrace",
  "get_power_two_unit_log_factoring_qubo",
  "mahler_lift_components",
  "mahler_lift_trace",
  "mahler_unit_power",
  "unit_log_coordinates",
]


def _mahler_orders(width: int) -> range:
  if width < 1:
    raise ValueError("width must be positive")
  return range(1, (width + 1) // 2 + 1)


def mahler_unit_power(exponent: int, width: int) -> int:
  """Return ``(5**exponent-1)/4 modulo 2**width`` via Mahler's sum.

  This is the exact arithmetic identity behind the compact-interface
  research.  It is intentionally a reference implementation: modular
  exponentiation is faster for very large widths, while this form exposes
  which binomial term first affects each output bit.
  """
  if exponent < 0:
    raise ValueError("exponent must be nonnegative")
  modulus = 1 << width
  return sum(
    (1 << (2 * (order - 1))) * math.comb(exponent, order)
    for order in _mahler_orders(width)
  ) % modulus


def mahler_lift_components(
    lower_exponent: int, width: int
) -> tuple[int, int, int]:
  """Return the three bits in the exact ``width -> width+1`` lift.

  ``lower_exponent`` contains the existing ``width`` exponent bits.  The
  returned tuple is ``(old_sum_carry, new_lucas_term, high_without_input)``.
  The new output bit is

  ``new_exponent_bit XOR high_without_input``.

  At an odd target width, the second component is
  ``C(lower_exponent, (target_width+1)/2) mod 2``.  Lucas' theorem evaluates
  it as a product of selected exponent bits.  The first component is
  essential: it is the overflow of all already-visible Mahler terms and is
  why appending only the Lucas bit does not constitute an inductive QUBO.
  """
  if width < 1:
    raise ValueError("width must be positive")
  if not 0 <= lower_exponent < 1 << width:
    raise ValueError("lower exponent does not fit the requested width")
  target_width = width + 1
  if target_width % 2:
    order = (target_width + 1) // 2
    new_lucas_term = int(
      (lower_exponent & order) == order
    )
  else:
    new_lucas_term = 0
  # Compute the total high-bit correction modulo only the precision it
  # needs.  Expanding C(e,k) as a giant integer is useful for the proof but
  # needlessly expensive at cryptographic widths.  Modular powering is the
  # fast evaluator of the same Mahler sum.
  normalized = (
    pow(5, lower_exponent, 1 << (target_width + 2)) - 1
  ) // 4
  high_without_input = (normalized >> width) & 1
  old_sum_carry = high_without_input ^ new_lucas_term
  return (
    old_sum_carry,
    new_lucas_term,
    high_without_input,
  )


def mahler_lift_trace(
    exponent: int, width: int
) -> tuple[tuple[int, int, int], ...]:
  """Compute every Mahler lift state with one modular power and O(width) work.

  Entry ``j-1`` is the component tuple for the ``j -> j+1`` lift.  This is
  the scalable semantic-state generator used to design and validate compact
  codebooks; unlike repeatedly expanding binomial coefficients, it remains
  practical at 4096 bits.
  """
  if width < 1:
    raise ValueError("width must be positive")
  if not 0 <= exponent < 1 << width:
    raise ValueError("exponent does not fit the requested width")
  normalized = (
    pow(5, exponent, 1 << (width + 2)) - 1
  ) // 4
  result = []
  for old_width in range(1, width):
    high_without_input = (
      ((normalized >> old_width) & 1)
      ^ ((exponent >> old_width) & 1)
    )
    target_width = old_width + 1
    if target_width % 2:
      order = (target_width + 1) // 2
      lucas = int((exponent & order) == order)
    else:
      lucas = 0
    result.append((
      high_without_input ^ lucas,
      lucas,
      high_without_input,
    ))
  return tuple(result)


def unit_log_coordinates(value: int, exponent: int) -> tuple[int, int]:
  """Return the unique ``(sign, exponent)`` of an odd residue modulo 2**r."""
  if exponent < 2:
    raise ValueError("exponent must be at least two")
  modulus = 1 << exponent
  value %= modulus
  if value % 2 == 0:
    raise ValueError("value must be odd")
  sign = (value >> 1) & 1
  residual = (-value if sign else value) % modulus
  inverse_power = pow(5, -1, modulus)
  logarithm = 0
  for bit in range(exponent - 2):
    if (residual >> (bit + 2)) & 1:
      logarithm |= 1 << bit
      residual = residual * inverse_power % modulus
    inverse_power = inverse_power * inverse_power % modulus
  if residual != 1:
    raise AssertionError("unit-log lifting did not reach one")
  return sign, logarithm


def _signed_residue(value: int, modulus: int) -> int:
  value %= modulus
  return value-modulus if value > modulus//2 else value


def _signed_width(bound: int) -> int:
  """Return a two's-complement width covering ``[-bound, bound]``."""
  if bound < 0:
    raise ValueError("bound must be nonnegative")
  width = 2
  while (1 << (width-1))-1 < bound:
    width += 1
  return width


def _signed_weight(bit: int, width: int) -> int:
  return -(1 << bit) if bit == width-1 else 1 << bit


def _encode_signed(value: int, width: int) -> tuple[int, ...]:
  minimum = -(1 << (width-1))
  maximum = (1 << (width-1))-1
  if not minimum <= value <= maximum:
    raise ValueError(
      f"signed value {value} does not fit [{minimum}, {maximum}]"
    )
  encoded = value if value >= 0 else value + (1 << width)
  return tuple((encoded >> bit) & 1 for bit in range(width))


def _bits(values: Sequence[int], variables: range) -> int:
  return sum(int(values[variable]) << bit for bit, variable in enumerate(
    variables
  ))


@dataclass(frozen=True)
class UnitLogLiftTrace:
  """Variable layout for one normalized binary-to-unit-log Hensel trace."""

  factor_variables: range
  factor_bits: int
  sign: int
  state_variables: tuple[range, ...]
  product_variables: tuple[range, ...]
  quotient_variables: tuple[range, ...]
  d_coefficients: tuple[int, ...]
  product_coefficients: tuple[int, ...]

  @property
  def width(self) -> int:
    return len(self.state_variables)

  @property
  def exponent_variables(self) -> tuple[int, ...]:
    return tuple(state.start for state in self.state_variables)

  @property
  def variable_count(self) -> int:
    variables = (
      *self.state_variables,
      *self.product_variables,
      *self.quotient_variables,
    )
    return sum(len(group) for group in variables)


@dataclass(frozen=True)
class PowerTwoUnitLogFactoringQubo:
  """Exact factored QUBO for one fixed-mod-4 factoring branch.

  All penalties are nonnegative integer QUBOs.  Energy zero is equivalent to
  both Hensel traces being correct and their unit exponents adding to the
  target exponent.  Since the modulus exponent is at least the sum of the
  factor widths, modular equality then implies ordinary integer equality.
  """

  target: int
  exponent: int
  sign_branch: int
  p_variables: range
  q_variables: range
  left_trace: UnitLogLiftTrace
  right_trace: UnitLogLiftTrace
  exponent_carry_variable: int
  variable_count: int
  target_sign: int
  target_exponent: int

  @property
  def input_variables(self) -> tuple[int, ...]:
    return tuple((*self.p_variables, *self.q_variables))

  @property
  def auxiliary_variables(self) -> int:
    return self.variable_count-len(self.input_variables)

  def _fixed_input_penalties(self, values: Sequence[int]) -> int:
    energy = 0
    for variables, sign in (
        (self.p_variables, self.sign_branch),
        (self.q_variables, self.sign_branch ^ self.target_sign),
    ):
      required = {0: 1, len(variables)-1: 1}
      if len(variables) > 1:
        required[1] = sign
      energy += sum(
        (int(values[variables.start+bit])-expected) ** 2
        for bit, expected in required.items()
      )
    return energy

  @staticmethod
  def _trace_energy(
      values: Sequence[int],
      trace: UnitLogLiftTrace,
  ) -> int:
    energy = 0
    initial = trace.state_variables[0]
    for bit, variable in enumerate(initial):
      factor_bit = bit+2
      ordinary = (
        int(values[trace.factor_variables.start+factor_bit])
        if factor_bit < trace.factor_bits else 0
      )
      expected = ordinary ^ trace.sign
      energy += (int(values[variable])-expected) ** 2

    for step, state in enumerate(trace.state_variables):
      width = len(state)
      modulus = 1 << width
      current = _bits(values, state)
      selector = int(values[state.start])
      products = trace.product_variables[step]
      product = selector
      for offset, variable in enumerate(products, 1):
        left = selector
        right = int(values[state.start+offset])
        output = int(values[variable])
        energy += (
          left*right - 2*left*output - 2*right*output + 3*output
        )
        product |= output << offset
      following = (
        _bits(values, trace.state_variables[step+1])
        if step+1 < trace.width else 0
      )
      quotient = sum(
        int(values[variable]) * _signed_weight(
          bit, len(trace.quotient_variables[step])
        )
        for bit, variable in enumerate(trace.quotient_variables[step])
      )
      residual = (
        current
        + trace.d_coefficients[step]*selector
        + trace.product_coefficients[step]*product
        - 2*following
        - modulus*quotient
      )
      energy += residual*residual
    return energy

  def energy(self, values: Sequence[int]) -> int:
    """Evaluate the factored QUBO without materializing its pair dictionary."""
    if len(values) != self.variable_count:
      raise ValueError(f"expected {self.variable_count} Boolean values")
    if any(value not in (0, 1, False, True) for value in values):
      raise ValueError("QUBO variables must be Boolean")
    left_exponent = sum(
      int(values[variable]) << bit
      for bit, variable in enumerate(self.left_trace.exponent_variables)
    )
    right_exponent = sum(
      int(values[variable]) << bit
      for bit, variable in enumerate(self.right_trace.exponent_variables)
    )
    exponent_modulus = 1 << (self.exponent-2)
    exponent_residual = (
      left_exponent + right_exponent - self.target_exponent
      - exponent_modulus*int(values[self.exponent_carry_variable])
    )
    return (
      self._fixed_input_penalties(values)
      + self._trace_energy(values, self.left_trace)
      + self._trace_energy(values, self.right_trace)
      + exponent_residual*exponent_residual
    )

  @staticmethod
  def _fill_trace_witness(
      values: bytearray,
      trace: UnitLogLiftTrace,
      factor: int,
      exponent: int,
  ) -> int:
    modulus = 1 << exponent
    normalized = (-factor if trace.sign else factor) % modulus
    current = (normalized-1)//4
    logarithm = 0
    inverse_power = pow(5, -1, modulus)
    for step, state in enumerate(trace.state_variables):
      width = len(state)
      step_modulus = 1 << width
      for bit, variable in enumerate(state):
        values[variable] = (current >> bit) & 1
      selector = current & 1
      logarithm |= selector << step
      product = selector*current
      for offset, variable in enumerate(trace.product_variables[step], 1):
        values[variable] = selector*((current >> offset) & 1)

      residual = 1 + (current << (step+2))
      if selector:
        residual = residual*inverse_power % modulus
      inverse_power = inverse_power*inverse_power % modulus
      following = (residual-1) >> (step+3)
      equation = (
        current
        + trace.d_coefficients[step]*selector
        + trace.product_coefficients[step]*product
        - 2*following
      )
      if equation % step_modulus:
        raise AssertionError("Hensel witness does not satisfy its congruence")
      quotient = equation//step_modulus
      encoded = _encode_signed(
        quotient, len(trace.quotient_variables[step])
      )
      for variable, value in zip(
          trace.quotient_variables[step], encoded):
        values[variable] = value
      current = following
    if current != 0:
      raise AssertionError("Hensel trace did not terminate")
    return logarithm

  def witness(self, left: int, right: int) -> bytearray:
    """Construct and verify the zero-energy trace for a known factor pair."""
    if left*right != self.target:
      raise ValueError("the supplied values do not factor the target")
    values = self.lifted_assignment(left, right)
    if self.energy(values) != 0:
      raise AssertionError("constructed unit-log witness has nonzero energy")
    return values

  def lifted_assignment(self, left: int, right: int) -> bytearray:
    """Fill the unique arithmetic traces for any inputs in this branch.

    The returned assignment has zero trace energy.  Its total energy is zero
    exactly when the two unit logarithms add to the target logarithm.
    """
    for value, variables, sign in (
        (left, self.p_variables, self.sign_branch),
        (right, self.q_variables, self.sign_branch ^ self.target_sign),
    ):
      if value.bit_length() != len(variables):
        raise ValueError("factor does not have the configured bit width")
      if value % 4 != (1 if sign == 0 else 3):
        raise ValueError("factor is in the other fixed-mod-4 branch")
    values = bytearray(self.variable_count)
    for bit, variable in enumerate(self.p_variables):
      values[variable] = (left >> bit) & 1
    for bit, variable in enumerate(self.q_variables):
      values[variable] = (right >> bit) & 1
    left_log = self._fill_trace_witness(
      values, self.left_trace, left, self.exponent
    )
    right_log = self._fill_trace_witness(
      values, self.right_trace, right, self.exponent
    )
    exponent_modulus = 1 << (self.exponent-2)
    total = left_log+right_log-self.target_exponent
    values[self.exponent_carry_variable] = int(total >= exponent_modulus)
    return values

  @staticmethod
  def _add_bqm(
      bqm: dict[tuple[int, int], int], left: int, right: int, value: int
  ) -> None:
    if value == 0:
      return
    key = (left, right) if left <= right else (right, left)
    updated = bqm.get(key, 0)+value
    if updated:
      bqm[key] = updated
    elif key in bqm:
      del bqm[key]

  @classmethod
  def _add_square(
      cls,
      bqm: dict[tuple[int, int], int],
      constant: int,
      terms: Iterable[tuple[int, int]],
  ) -> int:
    combined: dict[int, int] = {}
    for variable, coefficient in terms:
      combined[variable] = combined.get(variable, 0)+coefficient
    combined = {
      variable: coefficient
      for variable, coefficient in combined.items() if coefficient
    }
    ordered = tuple(combined.items())
    for variable, coefficient in ordered:
      cls._add_bqm(
        bqm, variable, variable,
        coefficient*coefficient+2*constant*coefficient,
      )
    for first, (left, left_coefficient) in enumerate(ordered):
      for right, right_coefficient in ordered[first+1:]:
        cls._add_bqm(
          bqm, left, right, 2*left_coefficient*right_coefficient
        )
    return constant*constant

  @classmethod
  def _add_and(
      cls,
      bqm: dict[tuple[int, int], int],
      left: int,
      right: int,
      output: int,
  ) -> None:
    cls._add_bqm(bqm, left, right, 1)
    cls._add_bqm(bqm, left, output, -2)
    cls._add_bqm(bqm, right, output, -2)
    cls._add_bqm(bqm, output, output, 3)

  def to_bqm(
      self, *, maximum_term_occurrences: int = 5_000_000
  ) -> tuple[dict[tuple[int, int], int], int]:
    """Expand the factored penalties into the project's sparse BQM mapping.

    Cryptographic-size models should remain factored.  ``maximum_term_occurrences``
    prevents an accidental cubic-size Python dictionary materialization.
    """
    bound = self.metrics()["expanded_term_occurrence_bound"]
    if bound > maximum_term_occurrences:
      raise MemoryError(
        f"expanded QUBO needs up to {bound:,} term occurrences; "
        "use factored energy evaluation or raise the explicit limit"
      )
    bqm: dict[tuple[int, int], int] = {}
    constant = 0
    for variables, sign in (
        (self.p_variables, self.sign_branch),
        (self.q_variables, self.sign_branch ^ self.target_sign),
    ):
      required = {0: 1, len(variables)-1: 1}
      if len(variables) > 1:
        required[1] = sign
      for bit, expected in required.items():
        constant += self._add_square(
          bqm, -expected, ((variables.start+bit, 1),)
        )

    for trace in (self.left_trace, self.right_trace):
      for bit, state_variable in enumerate(trace.state_variables[0]):
        factor_bit = bit+2
        if factor_bit < trace.factor_bits:
          factor_variable = trace.factor_variables.start+factor_bit
          if trace.sign:
            constant += self._add_square(
              bqm, -1,
              ((state_variable, 1), (factor_variable, 1)),
            )
          else:
            constant += self._add_square(
              bqm, 0,
              ((state_variable, 1), (factor_variable, -1)),
            )
        else:
          constant += self._add_square(
            bqm, -trace.sign, ((state_variable, 1),)
          )

      for step, state in enumerate(trace.state_variables):
        size = len(state)
        step_modulus = 1 << size
        products = trace.product_variables[step]
        for offset, output in enumerate(products, 1):
          self._add_and(
            bqm, state.start, state.start+offset, output
          )
        terms: list[tuple[int, int]] = [
          (variable, 1 << bit)
          for bit, variable in enumerate(state)
        ]
        terms.extend((
          (state.start, trace.d_coefficients[step]),
          (state.start, trace.product_coefficients[step]),
        ))
        terms.extend(
          (
            variable,
            trace.product_coefficients[step] << offset,
          )
          for offset, variable in enumerate(products, 1)
        )
        if step+1 < trace.width:
          terms.extend(
            (variable, -(1 << (bit+1)))
            for bit, variable in enumerate(
              trace.state_variables[step+1]
            )
          )
        terms.extend(
          (
            variable,
            -step_modulus*_signed_weight(
              bit, len(trace.quotient_variables[step])
            ),
          )
          for bit, variable in enumerate(trace.quotient_variables[step])
        )
        constant += self._add_square(bqm, 0, terms)

    exponent_modulus = 1 << (self.exponent-2)
    exponent_terms = [
      (variable, 1 << bit)
      for trace in (self.left_trace, self.right_trace)
      for bit, variable in enumerate(trace.exponent_variables)
    ]
    exponent_terms.append((
      self.exponent_carry_variable, -exponent_modulus
    ))
    constant += self._add_square(
      bqm, -self.target_exponent, exponent_terms
    )
    return bqm, constant

  def metrics(self) -> dict[str, int]:
    """Return exact variable counts and safe expanded-QUBO size bounds."""
    and_penalties = sum(
      sum(len(group) for group in trace.product_variables)
      for trace in (self.left_trace, self.right_trace)
    )
    square_widths = []
    maximum_linear_coefficient = 1
    for trace in (self.left_trace, self.right_trace):
      square_widths.extend(1 for _ in trace.state_variables[0])
      for step, state in enumerate(trace.state_variables):
        width = len(state)
        terms = (
          width
          + len(trace.product_variables[step])
          + (len(trace.state_variables[step+1])
             if step+1 < trace.width else 0)
          + len(trace.quotient_variables[step])
        )
        square_widths.append(terms)
        maximum_linear_coefficient = max(
          maximum_linear_coefficient,
          1 << (width-1),
          abs(trace.d_coefficients[step]),
          abs(trace.product_coefficients[step]) << max(0, width-1),
          (1 << width) * (1 << (
            len(trace.quotient_variables[step])-1
          )),
        )
    square_widths.extend((1,) * 6)
    square_widths.append(2*(self.exponent-2)+1)
    occurrence_bound = (
      4*and_penalties
      + sum(width*(width+1)//2 for width in square_widths)
    )
    return {
      "variables": self.variable_count,
      "input_variables": len(self.input_variables),
      "auxiliary_variables": self.auxiliary_variables,
      "hensel_state_variables": sum(
        sum(len(group) for group in trace.state_variables)
        for trace in (self.left_trace, self.right_trace)
      ),
      "witness_product_variables": and_penalties,
      "and_penalties": and_penalties,
      "square_penalties": len(square_widths),
      "expanded_term_occurrence_bound": occurrence_bound,
      "max_abs_coefficient_upper_bound": 2*maximum_linear_coefficient**2,
    }


def _allocate_trace(
    next_variable: int,
    factor_variables: range,
    factor_bits: int,
    sign: int,
    exponent: int,
) -> tuple[UnitLogLiftTrace, int]:
  width = exponent-2
  state_variables = []
  for size in range(width, 0, -1):
    state_variables.append(range(next_variable, next_variable+size))
    next_variable += size

  product_variables = []
  quotient_variables = []
  d_coefficients = []
  product_coefficients = []
  full_modulus = 1 << exponent
  inverse_power = pow(5, -1, full_modulus)
  for step, state in enumerate(state_variables):
    size = len(state)
    step_modulus = 1 << size
    products = range(next_variable, next_variable+max(0, size-1))
    next_variable += len(products)
    product_variables.append(products)

    unsigned_d = ((inverse_power-1) >> (step+2)) % step_modulus
    inverse_power = inverse_power*inverse_power % full_modulus
    d = _signed_residue(unsigned_d, step_modulus)
    product_coefficient = _signed_residue(
      (unsigned_d << (step+2)) % step_modulus,
      step_modulus,
    )
    d_coefficients.append(d)
    product_coefficients.append(product_coefficient)

    # Bound the non-quotient linear residual by the sum of coefficient
    # magnitudes.  This is intentionally conservative and keeps witness
    # generation solver-free.
    following_width = max(0, size-1)
    bound = (
      sum(1 << bit for bit in range(size))
      + abs(d)
      + abs(product_coefficient)*sum(
        1 << bit for bit in range(size)
      )
      + 2*sum(1 << bit for bit in range(following_width))
    )
    quotient_width = _signed_width(
      (bound+step_modulus-1)//step_modulus+1
    )
    quotient = range(next_variable, next_variable+quotient_width)
    next_variable += len(quotient)
    quotient_variables.append(quotient)

  return UnitLogLiftTrace(
    factor_variables=factor_variables,
    factor_bits=factor_bits,
    sign=sign,
    state_variables=tuple(state_variables),
    product_variables=tuple(product_variables),
    quotient_variables=tuple(quotient_variables),
    d_coefficients=tuple(d_coefficients),
    product_coefficients=tuple(product_coefficients),
  ), next_variable


def get_power_two_unit_log_factoring_qubo(
    target: int,
    pbits: int,
    qbits: int,
    *,
    sign_branch: int = 0,
    exponent: int | None = None,
) -> PowerTwoUnitLogFactoringQubo:
  """Construct an exact binary factoring QUBO through 2-adic unit logs.

  ``sign_branch`` fixes ``p mod 4`` to one (zero) or three (one).  The other
  factor's class is then determined by the target.  Solving both branches
  covers every odd factorization.

  The returned object is a factored representation of a genuine QUBO.  Its
  reference Hensel backend uses quadratic variables; the API is designed so
  a certified linear-auxiliary interface can replace those traces later.
  """
  if not isinstance(target, int) or target <= 0 or target % 2 == 0:
    raise ValueError("target must be a positive odd integer")
  if pbits < 3 or qbits < 3:
    raise ValueError("factor widths must be at least three")
  if sign_branch not in (0, 1):
    raise ValueError("sign_branch must be zero or one")
  minimum_exponent = pbits+qbits
  exponent = minimum_exponent if exponent is None else exponent
  if exponent < minimum_exponent:
    raise ValueError("exponent must be at least pbits + qbits")
  if target >= 1 << exponent:
    raise ValueError("target does not fit the selected power-of-two modulus")

  p_variables = range(0, pbits)
  q_variables = range(pbits, pbits+qbits)
  next_variable = pbits+qbits
  target_sign, target_exponent = unit_log_coordinates(target, exponent)
  left_trace, next_variable = _allocate_trace(
    next_variable, p_variables, pbits, sign_branch, exponent
  )
  right_trace, next_variable = _allocate_trace(
    next_variable,
    q_variables,
    qbits,
    sign_branch ^ target_sign,
    exponent,
  )
  exponent_carry = next_variable
  next_variable += 1
  return PowerTwoUnitLogFactoringQubo(
    target=target,
    exponent=exponent,
    sign_branch=sign_branch,
    p_variables=p_variables,
    q_variables=q_variables,
    left_trace=left_trace,
    right_trace=right_trace,
    exponent_carry_variable=exponent_carry,
    variable_count=next_variable,
    target_sign=target_sign,
    target_exponent=target_exponent,
  )
