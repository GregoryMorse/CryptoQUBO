"""Composable radix-block QUBOs for fixed-target integer factorization.

The compiler in this module reuses one exact multiplication certificate for
every pair of base-``2**digit_bits`` factor digits.  A tile exposes a redundant
subset-sum product word.  Those product coordinates are shifted by the digit
positions, decomposed into binary columns, and reduced to the fixed target by
a carry-save network.  Consequently no target-specific multiplication search
is performed: only the small digit tile is synthesized once.

For a 24-bit semiprime with balanced 12-bit factors and hexadecimal digits,
the construction uses nine copies of the same 4-by-4 tile.  The endpoint
factor bits are substituted as constants (odd and exact-width), rather than
penalized as additional logical variables.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Any, Hashable, Iterable, Mapping, Sequence

import dimod


__all__ = [
  "coefficient_two_serial_factoring_bqm",
  "coefficient_two_ported_serial_factoring_bqm",
  "coefficient_two_serial_witness",
  "carry_save_karatsuba_factoring_bqm",
  "carry_save_karatsuba_witness",
  "carry_save_crt_factoring_bqm",
  "carry_save_crt_witness",
  "carry_save_catalog_crt_factoring_bqm",
  "carry_save_catalog_crt_witness",
  "RadixMultiplicationTile",
  "high_band_radix_factoring_bqm",
  "high_band_radix_witness",
  "radix_block_factoring_bqm",
  "radix_block_witness",
]


Variable = Hashable
MappedVariable = Variable | int


@dataclass(frozen=True)
class RadixMultiplicationTile:
  """An exact, zero-auxiliary affine-band multiplication certificate."""

  first_minimum: int
  first_maximum: int
  first_step: int
  second_minimum: int
  second_maximum: int
  second_step: int
  first_basis: tuple[int, ...]
  second_basis: tuple[int, ...]
  output_basis: tuple[int, ...]
  coefficients: tuple[float, ...]
  zero_codes: Mapping[tuple[int, int], tuple[int, ...]]
  zero_words: Mapping[tuple[int, int], tuple[int, ...]]

  def __post_init__(self) -> None:
    n = self.visible_variables
    expected = n + n * (n - 1) // 2 + 1
    if len(self.coefficients) != expected:
      raise ValueError(
        f"tile has {len(self.coefficients)} coefficients; expected {expected}"
      )
    if self.first_step <= 0 or self.second_step <= 0:
      raise ValueError("tile operand steps must be positive")
    expected_pairs = {
      (first, second)
      for first in range(
        self.first_minimum, self.first_maximum + 1, self.first_step
      )
      for second in range(
        self.second_minimum, self.second_maximum + 1, self.second_step
      )
    }
    missing = expected_pairs - set(self.zero_codes)
    if missing:
      raise ValueError(f"tile codebook misses operand pairs {sorted(missing)[:8]}")
    if any(len(code) != len(self.output_basis) for code in self.zero_codes.values()):
      raise ValueError("tile output-code widths do not match the output basis")
    if set(self.zero_words) != expected_pairs:
      raise ValueError("tile must retain one complete zero word per operand pair")
    if any(len(word) != n for word in self.zero_words.values()):
      raise ValueError("tile zero-word widths do not match visible variables")

  @property
  def visible_variables(self) -> int:
    return (
      len(self.first_basis) + len(self.second_basis) + len(self.output_basis)
    )

  @classmethod
  def from_json(cls, path: str | Path) -> "RadixMultiplicationTile":
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    if payload.get("status") != "sat":
      raise ValueError(f"tile certificate is not SAT: {payload.get('status')!r}")
    first_width = len(payload["first_basis"])
    second_width = len(payload["second_basis"])
    output_width = len(payload["output_basis"])
    zero_codes: dict[tuple[int, int], tuple[int, ...]] = {}
    zero_words: dict[tuple[int, int], tuple[int, ...]] = {}
    for witness in payload.get("zero_witnesses", ()):
      semantic = tuple(map(int, witness["semantic"]))
      original = tuple(map(int, witness["original"]))
      if len(semantic) != 3:
        raise ValueError("expected multiplication semantic triple")
      code = original[
        first_width + second_width:
        first_width + second_width + output_width
      ]
      key = semantic[0], semantic[1]
      previous = zero_codes.setdefault(key, code)
      if previous != code:
        raise ValueError(f"certificate has inconsistent output codes for {key}")
      previous_word = zero_words.setdefault(key, original)
      if previous_word != original:
        raise ValueError(f"certificate has inconsistent zero words for {key}")
    return cls(
      first_minimum=int(payload["first_minimum"]),
      first_maximum=int(payload["first_maximum"]),
      first_step=int(payload["first_step"]),
      second_minimum=int(payload["second_minimum"]),
      second_maximum=int(payload["second_maximum"]),
      second_step=int(payload["second_step"]),
      first_basis=tuple(map(int, payload["first_basis"])),
      second_basis=tuple(map(int, payload["second_basis"])),
      output_basis=tuple(map(int, payload["output_basis"])),
      coefficients=tuple(map(float, payload["coefficients"])),
      zero_codes=zero_codes,
      zero_words=zero_words,
    )


class _QuboBuilder:
  def __init__(self) -> None:
    self.linear: dict[Variable, float] = {}
    self.quadratic: dict[tuple[Variable, Variable], float] = {}
    self.offset = 0.0
    self.serial = 0
    self.operations: list[tuple[Any, ...]] = []

  def auxiliary(self, prefix: str) -> str:
    result = f"{prefix}{self.serial}"
    self.serial += 1
    return result

  def add_linear(self, variable: Variable, bias: float) -> None:
    self.linear[variable] = self.linear.get(variable, 0.0) + bias

  def add_quadratic(
      self, first: Variable, second: Variable, bias: float
  ) -> None:
    if first == second:
      self.add_linear(first, bias)
      return
    key = tuple(sorted((first, second), key=str))
    self.quadratic[key] = self.quadratic.get(key, 0.0) + bias

  def add_mapped_dense_qubo(
      self,
      coefficients: Sequence[float],
      variables: Sequence[MappedVariable],
  ) -> None:
    """Add a dense QUBO after substituting mapped Boolean constants."""
    n = len(variables)
    expected = n + n * (n - 1) // 2 + 1
    if len(coefficients) != expected:
      raise ValueError(f"expected {expected} dense coefficients")

    def add_term(bias: float, factors: Sequence[MappedVariable]) -> None:
      if not bias or any(value == 0 for value in factors if isinstance(value, int)):
        return
      live = [value for value in factors if not isinstance(value, int)]
      if not live:
        self.offset += bias
      elif len(live) == 1:
        self.add_linear(live[0], bias)
      else:
        self.add_quadratic(live[0], live[1], bias)

    for variable, bias in zip(variables, coefficients[:n]):
      add_term(float(bias), (variable,))
    position = n
    for first in range(n):
      for second in range(first + 1, n):
        add_term(
          float(coefficients[position]),
          (variables[first], variables[second]),
        )
        position += 1
    self.offset += float(coefficients[position])

  def square(
      self, terms: Iterable[tuple[Variable, int]], constant: int = 0
  ) -> None:
    combined: dict[Variable, int] = {}
    for variable, coefficient in terms:
      combined[variable] = combined.get(variable, 0) + coefficient
    combined = {key: value for key, value in combined.items() if value}
    self.offset += constant * constant
    items = list(combined.items())
    for variable, coefficient in items:
      self.add_linear(
        variable, coefficient * coefficient + 2 * constant * coefficient
      )
    for index, (first, first_coefficient) in enumerate(items):
      for second, second_coefficient in items[index + 1:]:
        self.add_quadratic(
          first, second, 2 * first_coefficient * second_coefficient
        )

  def full_adder(
      self, inputs: tuple[MappedVariable, ...], target_bit: int | None = None
  ) -> tuple[Variable | None, Variable]:
    if not 1 <= len(inputs) <= 3:
      raise ValueError("a full-adder needs one to three inputs")
    constant = sum(
      value for value in inputs if isinstance(value, int)
    )
    live = tuple(value for value in inputs if not isinstance(value, int))
    carry = self.auxiliary("bc")
    if target_bit is None:
      summation = self.auxiliary("bs")
      self.square(
        [(variable, 1) for variable in live]
        + [(summation, -1), (carry, -2)],
        constant,
      )
      self.operations.append(("adder", inputs, summation, carry))
      return summation, carry
    self.square(
      [(variable, 1) for variable in live] + [(carry, -2)],
      constant - target_bit,
    )
    self.operations.append(("target_adder", inputs, target_bit, carry))
    return None, carry

  def bqm(self) -> dimod.BinaryQuadraticModel:
    return dimod.BinaryQuadraticModel(
      {key: value for key, value in self.linear.items() if value},
      {key: value for key, value in self.quadratic.items() if value},
      self.offset,
      dimod.BINARY,
    )


_DUPLICATED_AND_DENSE = (
  0, 0, 2, 2,
  1, -1, -1, -1, -1, -1,
  0,
)

# Dense variable order is (p,q,a,b,s,c,z,w,u).  The local zero set is
# p+q+a*b=s+2*c, z=w=a*b, and u=c.
_PRODUCT_ADDER_DENSE = (
  1, 1, 0, 0, 1, 2, 2, 2, 2,
  2, 0, 0, -2, -2, 1, 1, -2,
  0, 0, -2, -2, 1, 1, -2,
  1, 0, 0, -1, -1, 0,
  0, 0, -1, -1, 0,
  2, -1, -1, 2,
  0, -2, 0,
  0, -2,
  0,
  0,
)


def _gauged_dense_qubo(
    coefficients: Sequence[int | float],
    flips: Sequence[int | bool],
) -> tuple[float, ...]:
  """Substitute semantic bit ``x_i = physical_i XOR flips_i``."""
  flips = tuple(map(int, flips))
  n = len(flips)
  expected = n + n * (n - 1) // 2 + 1
  if len(coefficients) != expected or any(bit not in (0, 1) for bit in flips):
    raise ValueError("invalid dense QUBO or Boolean gauge")
  linear = list(map(float, coefficients[:n]))
  pairs: dict[tuple[int, int], float] = {}
  position = n
  for first in range(n):
    for second in range(first + 1, n):
      pairs[first, second] = float(coefficients[position])
      position += 1
  constant = float(coefficients[position])
  gauged_constant = constant + sum(
    linear[index] * flips[index] for index in range(n)
  ) + sum(
    value * flips[first] * flips[second]
    for (first, second), value in pairs.items()
  )
  gauged_linear = tuple(
    (1 - 2 * flips[index]) * (
      linear[index] + sum(
        pairs[min(index, other), max(index, other)] * flips[other]
        for other in range(n) if other != index
      )
    )
    for index in range(n)
  )
  gauged_pairs = tuple(
    pairs[first, second]
    * (1 - 2 * flips[first]) * (1 - 2 * flips[second])
    for first in range(n)
    for second in range(first + 1, n)
  )
  return (*gauged_linear, *gauged_pairs, gauged_constant)


# The factor bits are stored complemented in both tiles.  The row-zero AND
# exposes z uncomplemented and makes its factor fields zero.  The compressor
# has zero fields on a,b,s,c and fields two on p,q, so producer/consumer fields
# add to at most two throughout the array.
_ROW_ZERO_AND_QUBO = _gauged_dense_qubo(
  _DUPLICATED_AND_DENSE, (1, 1, 0, 1)
)
_PRODUCT_ADDER_QUBO = _gauged_dense_qubo(
  _PRODUCT_ADDER_DENSE, (0, 0, 1, 1, 0, 0, 0, 1, 0)
)


def coefficient_two_serial_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    *,
    factor_ports: bool = False,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile exact-width odd ``P*Q=target`` with integer max-Q two.

  The construction is a solver-free serial multiplication array.  Its local
  compressor absorbs one partial product directly into
  ``p+q+a*b=s+2*c`` and exposes duplicate product/carry wires.  A fixed gauge
  makes the factor-input fields zero and makes every producer/consumer field
  sum at most two.  No target-specific synthesis or factor information is
  used; only the final product bits are pinned to ``target``.

  Without factor ports the construction uses ``5*m*n - 2*m + n - 4``
  Boolean variables after the four exact-width/odd endpoint bits are
  substituted.  ``factor_ports=True`` replaces high-fanout factor wires by
  coefficient-two equality paths.
  """
  if target <= 0 or left_bits < 2 or right_bits < 2:
    raise ValueError("positive target and factor widths >= 2 required")
  width = left_bits + right_bits
  if target >= 1 << width:
    raise ValueError("target does not fit below the product width")
  builder = _QuboBuilder()
  def factor_ports_for_bit(
      prefix: str, bit: int, width: int, uses: int,
  ) -> tuple[MappedVariable, ...]:
    # Semantic endpoints are one; the physical gauge stores their complement.
    if bit in (0, width - 1):
      return (0,) * uses
    if not factor_ports:
      return (f"{prefix}{bit}",) * uses
    return tuple(f"{prefix}{bit}u{use}" for use in range(uses))

  left_ports = tuple(
    factor_ports_for_bit("q2p", bit, left_bits, right_bits)
    for bit in range(left_bits)
  )
  right_ports = tuple(
    factor_ports_for_bit("q2q", bit, right_bits, left_bits)
    for bit in range(right_bits)
  )
  if factor_ports:
    for ports in (*left_ports, *right_ports):
      for first, second in zip(ports, ports[1:]):
        if isinstance(first, int) or isinstance(second, int):
          continue
        builder.square(((first, 1), (second, -1)), 0)
  operations: list[tuple[Any, ...]] = []
  accumulator: dict[int, Variable] = {}

  # The first multiplier row is just a bank of duplicated ANDs.
  for bit in range(left_bits):
    output = builder.auxiliary("q2a")
    duplicate = builder.auxiliary("q2ad")
    builder.add_mapped_dense_qubo(
      _ROW_ZERO_AND_QUBO,
      (left_ports[bit][0], right_ports[0][bit], output, duplicate),
    )
    accumulator[bit] = output
    operations.append((
      "row_zero_and", bit, 0, output, duplicate,
    ))

  # Add every later shifted partial-product row with the composable tile.
  for right_bit in range(1, right_bits):
    carry: MappedVariable = 0
    for left_bit in range(left_bits):
      column = right_bit + left_bit
      prior: MappedVariable = accumulator.get(column, 0)
      summation = builder.auxiliary("q2s")
      next_carry = builder.auxiliary("q2c")
      product = builder.auxiliary("q2z")
      product_copy = builder.auxiliary("q2zd")
      carry_copy = builder.auxiliary("q2cd")
      builder.add_mapped_dense_qubo(
        _PRODUCT_ADDER_QUBO,
        (
          prior, carry,
          left_ports[left_bit][right_bit],
          right_ports[right_bit][left_bit],
          summation, next_carry, product, product_copy, carry_copy,
        ),
      )
      accumulator[column] = summation
      operations.append((
        "product_adder", left_bit, right_bit, prior, carry,
        summation, next_carry, product, product_copy, carry_copy,
      ))
      carry = next_carry
    accumulator[right_bit + left_bits] = carry

  # Every final product bit is an arithmetic output of the universal array.
  # Pinning it uses only target bits, never either factor.
  for bit in range(width):
    variable = accumulator.get(bit)
    target_bit = (target >> bit) & 1
    if variable is None:
      if target_bit:
        builder.offset += 1
      continue
    builder.square(((variable, 1),), -target_bit)

  bqm = builder.bqm()
  maximum = max(
    [abs(value) for value in bqm.linear.values()]
    + [abs(value) for value in bqm.quadratic.values()]
    + [0.0]
  )
  if maximum > 2:
    raise AssertionError(
      f"coefficient-two serial compiler accumulated coefficient {maximum}"
    )
  port_overhead = 0
  if factor_ports:
    port_overhead = (
      (left_bits - 2) * (right_bits - 1)
      + (right_bits - 2) * (left_bits - 1)
    )
  expected_variables = (
    5 * left_bits * right_bits - 2 * left_bits + right_bits - 4
    + port_overhead
  )
  if len(bqm.variables) != expected_variables:
    raise AssertionError(
      f"expected {expected_variables} variables, got {len(bqm.variables)}"
    )
  metadata = {
    "construction": (
      "coefficient_two_ported_serial_product_full_adder"
      if factor_ports else "coefficient_two_serial_product_full_adder"
    ),
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "left_radix": [1 << bit for bit in range(left_bits)],
    "right_radix": [1 << bit for bit in range(right_bits)],
    "left_variables": sorted({
      variable for ports in left_ports for variable in ports
      if not isinstance(variable, int)
    }),
    "right_variables": sorted({
      variable for ports in right_ports for variable in ports
      if not isinstance(variable, int)
    }),
    "left_physical": [ports[0] for ports in left_ports],
    "right_physical": [ports[0] for ports in right_ports],
    "left_physical_ports": [list(ports) for ports in left_ports],
    "right_physical_ports": [list(ports) for ports in right_ports],
    "accumulator": {str(bit): value for bit, value in accumulator.items()},
    "operations": operations,
    "maximum_abs_q": maximum,
    "factor_ports": factor_ports,
    "port_overhead": port_overhead,
    "variable_formula": (
      "5*m*n - 2*m + n - 4 + (m-2)*(n-1) + (n-2)*(m-1)"
      if factor_ports else "5*m*n - 2*m + n - 4"
    ),
  }
  return bqm, metadata


def coefficient_two_ported_serial_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile the coefficient-two array with bounded-degree factor ports."""
  return coefficient_two_serial_factoring_bqm(
    target, left_bits, right_bits, factor_ports=True
  )


def coefficient_two_serial_witness(
    metadata: Mapping[str, Any],
    left_value: int,
    right_value: int,
) -> dict[Variable, int]:
  """Return the deterministic zero candidate for the serial compiler."""
  left_bits, right_bits = map(int, metadata["factor_bits"])
  sample: dict[Variable, int] = {}
  left_values = tuple((left_value >> bit) & 1 for bit in range(left_bits))
  right_values = tuple((right_value >> bit) & 1 for bit in range(right_bits))
  left_ports = metadata.get("left_physical_ports") or [
    [variable] for variable in metadata["left_physical"]
  ]
  right_ports = metadata.get("right_physical_ports") or [
    [variable] for variable in metadata["right_physical"]
  ]
  for bit, ports in enumerate(left_ports):
    for variable in ports:
      if not isinstance(variable, int):
        sample[variable] = 1 - left_values[bit]
  for bit, ports in enumerate(right_ports):
    for variable in ports:
      if not isinstance(variable, int):
        sample[variable] = 1 - right_values[bit]

  accumulator: dict[int, int] = {}
  for operation in metadata["operations"]:
    if operation[0] == "row_zero_and":
      _, left_bit, right_bit, output, duplicate = operation
      product = left_values[left_bit] * right_values[right_bit]
      sample[output] = product
      sample[duplicate] = 1 - product
      accumulator[left_bit] = product
      continue
    (
      _, left_bit, right_bit, prior_wire, carry_wire,
      summation, next_carry, product, product_copy, carry_copy,
    ) = operation
    column = left_bit + right_bit
    prior = accumulator.get(column, 0)
    carry = 0 if isinstance(carry_wire, int) else sample[carry_wire]
    partial = left_values[left_bit] * right_values[right_bit]
    total = prior + carry + partial
    sample[summation] = total & 1
    sample[next_carry] = total >> 1
    sample[product] = partial
    sample[product_copy] = 1 - partial
    sample[carry_copy] = total >> 1
    accumulator[column] = total & 1
    if left_bit == left_bits - 1:
      accumulator[column + 1] = total >> 1
  return sample


def _fixed_factor_bits(bits: int, padded_bits: int) -> dict[int, int]:
  if bits < 2 or padded_bits < bits:
    raise ValueError("factor widths must contain at least two bits")
  fixed = {0: 1, bits - 1: 1}
  fixed.update({index: 0 for index in range(bits, padded_bits)})
  return fixed


def _reduce_positive_weighted_sum(
    builder: _QuboBuilder,
    columns: list[list[MappedVariable]],
    width: int,
) -> tuple[MappedVariable, ...]:
  """Reduce positive weighted Boolean terms to a binary output word."""
  if len(columns) < width + 1:
    columns.extend([] for _ in range(width + 1 - len(columns)))
  for column in range(width):
    while len(columns[column]) > 2:
      inputs = tuple(columns[column].pop() for _ in range(3))
      summation, carry = builder.full_adder(inputs)
      assert summation is not None
      columns[column].append(summation)
      columns[column + 1].append(carry)
  result: list[MappedVariable] = []
  ripple: MappedVariable | None = None
  for column in range(width):
    inputs = list(columns[column])
    if ripple is not None:
      inputs.append(ripple)
    if not inputs:
      result.append(0)
      ripple = None
    elif len(inputs) == 1:
      result.append(inputs[0])
      ripple = None
    else:
      if len(inputs) > 3:
        raise AssertionError("carry-save reduction left too many row bits")
      summation, carry = builder.full_adder(tuple(inputs))
      assert summation is not None
      result.append(summation)
      ripple = carry
  if ripple is not None:
    builder.add_linear(ripple, 1)
  for value in columns[width]:
    if isinstance(value, int):
      if value:
        raise AssertionError("positive constant exceeds reduction width")
    else:
      builder.add_linear(value, 1)
  return tuple(result)


def _add_bit_equality(
    builder: _QuboBuilder, first: MappedVariable, second: MappedVariable
) -> None:
  if isinstance(first, int) and isinstance(second, int):
    if first != second:
      builder.offset += 1
    return
  if isinstance(first, int):
    variable = second
    assert not isinstance(variable, int)
    builder.square(((variable, 1),), -first)
    return
  if isinstance(second, int):
    builder.square(((first, 1),), -second)
    return
  builder.square(((first, 1), (second, -1)))


class _PortedArithmeticBuilder:
  """Bounded-fanout arithmetic circuit over nonnegative QUBO atoms.

  The first consumption uses the producer wire directly; every subsequent
  consumption receives a fresh logical port.  Ports of one wire form a path
  under ``(x-y)^2``.  Since AND, adder, equality, and pin atoms are all
  nonnegative, unit-strength paths preserve the exact projected zero set
  without a width-dependent penalty.
  """

  def __init__(self) -> None:
    self.builder = _QuboBuilder()
    self.last_port: dict[Variable, Variable] = {}
    self.consumed: set[Variable] = set()

  def use(self, value: MappedVariable) -> MappedVariable:
    if isinstance(value, int):
      return value
    if value not in self.consumed:
      self.consumed.add(value)
      self.last_port[value] = value
      return value
    port = self.builder.auxiliary("kp")
    prior = self.last_port.get(value, value)
    _add_bit_equality(self.builder, prior, port)
    self.builder.operations.append(("copy", prior, port))
    self.last_port[value] = port
    return port

  def and_gate(
      self, first: MappedVariable, second: MappedVariable
  ) -> MappedVariable:
    if isinstance(first, int):
      return 0 if first == 0 else second
    if isinstance(second, int):
      return 0 if second == 0 else first
    first_port = self.use(first)
    second_port = self.use(second)
    assert not isinstance(first_port, int)
    assert not isinstance(second_port, int)
    output = self.builder.auxiliary("ka")
    # ab-2az-2bz+3z is nonnegative and vanishes exactly at z=ab.
    self.builder.add_quadratic(first_port, second_port, 1)
    self.builder.add_quadratic(first_port, output, -2)
    self.builder.add_quadratic(second_port, output, -2)
    self.builder.add_linear(output, 3)
    self.builder.operations.append(
      ("and", first_port, second_port, output)
    )
    return output

  def full_adder(
      self, inputs: Sequence[MappedVariable]
  ) -> tuple[MappedVariable, MappedVariable]:
    live = tuple(self.use(value) for value in inputs)
    summation, carry = self.builder.full_adder(live)
    assert summation is not None
    return summation, carry

  def reduce_positive(
      self, columns: Sequence[Sequence[MappedVariable]], width: int
  ) -> tuple[MappedVariable, ...]:
    work = [list(column) for column in columns]
    if len(work) < width + 1:
      work.extend([] for _ in range(width + 1 - len(work)))
    for column in range(width):
      while len(work[column]) > 2:
        inputs = tuple(work[column].pop() for _ in range(3))
        summation, carry = self.full_adder(inputs)
        work[column].append(summation)
        work[column + 1].append(carry)
    result: list[MappedVariable] = []
    ripple: MappedVariable | None = None
    for column in range(width):
      inputs = list(work[column])
      if ripple is not None:
        inputs.append(ripple)
      if not inputs:
        result.append(0)
        ripple = None
      elif len(inputs) == 1:
        result.append(inputs[0])
        ripple = None
      else:
        if len(inputs) > 3:
          raise AssertionError("carry-save reduction left too many bits")
        summation, ripple = self.full_adder(inputs)
        result.append(summation)
    overflow = ([] if ripple is None else [ripple]) + work[width]
    for value in overflow:
      if isinstance(value, int):
        if value:
          self.builder.offset += 1
      else:
        port = self.use(value)
        assert not isinstance(port, int)
        self.builder.add_linear(port, 1)
    return tuple(result)

  @staticmethod
  def append_word(
      columns: list[list[MappedVariable]],
      word: Sequence[MappedVariable], shift: int = 0,
  ) -> None:
    needed = shift + len(word)
    if len(columns) < needed:
      columns.extend([] for _ in range(needed - len(columns)))
    for bit, value in enumerate(word):
      if not isinstance(value, int) or value:
        columns[shift + bit].append(value)

  def add_words(
      self, first: Sequence[MappedVariable], second: Sequence[MappedVariable]
  ) -> tuple[MappedVariable, ...]:
    width = max(len(first), len(second)) + 1
    columns: list[list[MappedVariable]] = [[] for _ in range(width + 1)]
    self.append_word(columns, first)
    self.append_word(columns, second)
    return self.reduce_positive(columns, width)

  def schoolbook_product(
      self, first: Sequence[MappedVariable], second: Sequence[MappedVariable]
  ) -> tuple[MappedVariable, ...]:
    width = len(first) + len(second)
    columns: list[list[MappedVariable]] = [[] for _ in range(width + 1)]
    for first_bit, first_value in enumerate(first):
      for second_bit, second_value in enumerate(second):
        product = self.and_gate(first_value, second_value)
        if not isinstance(product, int) or product:
          columns[first_bit + second_bit].append(product)
    return self.reduce_positive(columns, width)

  def karatsuba_product(
      self,
      first: Sequence[MappedVariable],
      second: Sequence[MappedVariable],
      *,
      basecase: int,
  ) -> tuple[MappedVariable, ...]:
    if len(first) != len(second) or len(first) <= basecase:
      return self.schoolbook_product(first, second)
    width = len(first)
    split = width // 2
    first_low, first_high = first[:split], first[split:]
    second_low, second_high = second[:split], second[split:]
    first_sum = self.add_words(first_low, first_high)
    second_sum = self.add_words(second_low, second_high)
    low_product = self.karatsuba_product(
      first_low, second_low, basecase=basecase
    )
    high_product = self.karatsuba_product(
      first_high, second_high, basecase=basecase
    )
    # At odd widths the sum word can retain the parent's width (for example
    # 1+2 bits -> 3 bits).  Recursing on that branch would not decrease the
    # problem, so use the bounded-fanin schoolbook leaf there.
    if len(first_sum) >= width or len(second_sum) >= width:
      sum_product = self.schoolbook_product(first_sum, second_sum)
    else:
      sum_product = self.karatsuba_product(
        first_sum, second_sum, basecase=basecase
      )

    output = tuple(
      self.builder.auxiliary("ko") for _ in range(2 * width)
    )
    self.builder.operations.append(
      ("word_product", tuple(first), tuple(second), output)
    )
    left_maximum = (
      (1 << (2 * width)) - 1
      + (1 << split) * (
        (1 << len(low_product)) - 1
        + (1 << len(high_product)) - 1
      )
    )
    right_maximum = (
      (1 << len(low_product)) - 1
      + (1 << split) * ((1 << len(sum_product)) - 1)
      + (1 << (2 * split)) * ((1 << len(high_product)) - 1)
    )
    balance_width = max(left_maximum, right_maximum).bit_length()
    left_columns: list[list[MappedVariable]] = [
      [] for _ in range(balance_width + 1)
    ]
    right_columns: list[list[MappedVariable]] = [
      [] for _ in range(balance_width + 1)
    ]
    self.append_word(left_columns, output)
    self.append_word(left_columns, low_product, split)
    self.append_word(left_columns, high_product, split)
    self.append_word(right_columns, low_product)
    self.append_word(right_columns, sum_product, split)
    self.append_word(right_columns, high_product, 2 * split)
    left_word = self.reduce_positive(left_columns, balance_width)
    right_word = self.reduce_positive(right_columns, balance_width)
    for left, right in zip(left_word, right_word):
      _add_bit_equality(self.builder, self.use(left), self.use(right))
    return output


def carry_save_karatsuba_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    *,
    basecase: int = 3,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile exact fixed-target multiplication through ported Karatsuba.

  The recurrence uses only nonnegative AND, full-adder, equality, and pin
  atoms.  The middle product is recombined without signed arithmetic through

  ``out + 2**m*(z0+z2) = z0 + 2**m*z1 + 2**(2*m)*z2``.

  Consequently all logical wire copying can use unit equality paths and the
  projected zero set is exactly the promised bounded factorization problem.
  """
  if target <= 0 or left_bits < 2 or right_bits < 2:
    raise ValueError("target and factor widths must be positive")
  if basecase < 1:
    raise ValueError("basecase must be positive")
  if target >= 1 << (left_bits + right_bits):
    raise ValueError("target exceeds the factor product range")
  circuit = _PortedArithmeticBuilder()
  fixed_left = _fixed_factor_bits(left_bits, left_bits)
  fixed_right = _fixed_factor_bits(right_bits, right_bits)

  def factor_word(side: str, bits: int, fixed: Mapping[int, int]):
    return tuple(
      fixed[bit] if bit in fixed else f"{side}{bit}"
      for bit in range(bits)
    )

  left_word = factor_word("p", left_bits, fixed_left)
  right_word = factor_word("q", right_bits, fixed_right)
  # Zero-extend unequal factor ranges to a common Karatsuba width.  Without
  # this normalization an odd target width (for example 13-by-12 factors)
  # silently fell back to schoolbook multiplication at the root, making the
  # nominal Karatsuba frontier incomparable across consecutive bit lengths.
  common_width = max(len(left_word), len(right_word))
  left_word = left_word + (0,) * (common_width - len(left_word))
  right_word = right_word + (0,) * (common_width - len(right_word))
  product = circuit.karatsuba_product(
    left_word, right_word, basecase=basecase
  )
  for bit, value in enumerate(product):
    port = circuit.use(value)
    _add_bit_equality(circuit.builder, port, (target >> bit) & 1)
  bqm = circuit.builder.bqm()
  degrees = {variable: bqm.degree(variable) for variable in bqm.variables}
  metadata = {
    "compiler": "carry-save-ported-karatsuba",
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "left_radix": [1 << bit for bit in range(left_bits)],
    "right_radix": [1 << bit for bit in range(right_bits)],
    "basecase": basecase,
    "left_word": list(left_word),
    "right_word": list(right_word),
    "product_word": list(product),
    "operations": list(circuit.builder.operations),
    "maximum_degree": max(degrees.values(), default=0),
  }
  return bqm, metadata


def carry_save_karatsuba_witness(
    metadata: Mapping[str, Any], left_value: int, right_value: int
) -> dict[Variable, int]:
  """Return the deterministic zero-energy Karatsuba circuit witness."""
  if left_value * right_value != int(metadata["target"]):
    raise ValueError("witness factors do not multiply to the target")
  left_bits, right_bits = map(int, metadata["factor_bits"])
  sample: dict[Variable, int] = {}
  for side, value, bits in (
      ("p", left_value, left_bits), ("q", right_value, right_bits)
  ):
    if value % 2 != 1 or value.bit_length() != bits:
      raise ValueError(f"{side} witness is not odd exact-width")
    for bit in range(1, bits - 1):
      sample[f"{side}{bit}"] = (value >> bit) & 1

  def value_of(variable: MappedVariable) -> int:
    return variable if isinstance(variable, int) else sample[variable]

  for operation in metadata["operations"]:
    kind = operation[0]
    if kind == "copy":
      _, source, destination = operation
      sample[destination] = value_of(source)
    elif kind == "and":
      _, first, second, output = operation
      sample[output] = value_of(first) * value_of(second)
    elif kind == "adder":
      _, inputs, summation, carry = operation
      total = sum(value_of(value) for value in inputs)
      sample[summation] = total & 1
      sample[carry] = total >> 1
    elif kind == "target_adder":
      _, inputs, target_bit, carry = operation
      total = sum(value_of(value) for value in inputs)
      if (total & 1) != target_bit:
        raise AssertionError("target adder witness has the wrong low bit")
      sample[carry] = total >> 1
    elif kind == "word_product":
      _, first, second, output = operation
      first_value = sum(value_of(value) << bit
                        for bit, value in enumerate(first))
      second_value = sum(value_of(value) << bit
                         for bit, value in enumerate(second))
      product = first_value * second_value
      for bit, variable in enumerate(output):
        sample[variable] = (product >> bit) & 1
    else:
      raise AssertionError(f"unknown Karatsuba operation {kind!r}")
  return sample


def _bounded_unsigned_weights(maximum: int) -> tuple[int, ...]:
  if maximum < 0:
    raise ValueError("bounded word maximum must be nonnegative")
  if maximum == 0:
    return ()
  width = maximum.bit_length()
  return tuple(
    [1 << bit for bit in range(width - 1)]
    + [maximum + 1 - (1 << (width - 1))]
  )


def _encode_bounded_value(
    value: int, weights: Sequence[int]
) -> tuple[int, ...]:
  if value < 0 or value > sum(weights):
    raise ValueError("value is outside the bounded word")
  if not weights:
    return ()
  # _bounded_unsigned_weights() emits an ordinary binary prefix and one
  # clipped top weight. Its old generic subset-sum replay could enumerate
  # billions of partial sums for a wide residue fold. Prefer the prefix
  # whenever it fits, exactly as the generic routine did.
  radix = 1 << (len(weights) - 1)
  if 1 <= weights[-1] <= radix and all(
      weight == 1 << bit for bit, weight in enumerate(weights[:-1])
  ):
    high = int(value >= radix)
    remainder = value - high * weights[-1]
    return (*((remainder >> bit) & 1 for bit in range(len(weights) - 1)), high)
  states: dict[int, tuple[int, ...]] = {0: ()}
  for weight in weights:
    next_states = {total: code + (0,) for total, code in states.items()}
    for total, code in states.items():
      candidate = total + weight
      if candidate <= value and candidate not in next_states:
        next_states[candidate] = code + (1,)
    states = next_states
  if value not in states:
    raise AssertionError("bounded weights lost interval coverage")
  return states[value]


def _append_weighted_value(
    columns: list[list[MappedVariable]],
    variable: MappedVariable,
    weight: int,
) -> None:
  if weight < 0:
    raise ValueError("positive reducer received a negative weight")
  bit = 0
  while weight:
    if weight & 1:
      if len(columns) <= bit:
        columns.extend([] for _ in range(bit + 1 - len(columns)))
      columns[bit].append(variable)
    bit += 1
    weight >>= 1


def _ported_weighted_equality(
    circuit: _PortedArithmeticBuilder,
    left: Sequence[tuple[MappedVariable, int]],
    right: Sequence[tuple[MappedVariable, int]],
    *,
    left_constant: int = 0,
    right_constant: int = 0,
) -> None:
  if left_constant < 0 or right_constant < 0:
    raise ValueError("carry-save equality constants must be nonnegative")
  left_columns: list[list[MappedVariable]] = []
  right_columns: list[list[MappedVariable]] = []
  for value, weight in left:
    _append_signed_weight(
      left_columns, right_columns, value, weight, side="left"
    )
  for value, weight in right:
    _append_signed_weight(
      left_columns, right_columns, value, weight, side="right"
    )
  _append_weighted_value(left_columns, 1, left_constant)
  _append_weighted_value(right_columns, 1, right_constant)
  width = max(
    _positive_sum_upper_bound(left_columns),
    _positive_sum_upper_bound(right_columns),
  ).bit_length()
  if width == 0:
    return
  left_word = circuit.reduce_positive(left_columns, width)
  right_word = circuit.reduce_positive(right_columns, width)
  for first, second in zip(left_word, right_word):
    _add_bit_equality(circuit.builder, circuit.use(first), circuit.use(second))


def carry_save_crt_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    moduli: Sequence[int],
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile a complete bounded-factor CRT QUBO with sparse carry networks.

  Euclidean reduction is expressed as ``P = m*q + r`` using bounded subset
  words for both ``q`` and ``r``.  Each modular product leaf then enforces
  ``r_P*r_Q = target % m + m*t``.  Every weighted equality is implemented by
  bounded-fanin carry-save networks rather than a dense squared affine form.
  """
  if target <= 0 or left_bits < 2 or right_bits < 2:
    raise ValueError("positive target and factor widths >= 2 required")
  normalized_moduli = tuple(dict.fromkeys(map(int, moduli)))
  if not normalized_moduli or any(modulus < 2 for modulus in normalized_moduli):
    raise ValueError("CRT requires moduli >= 2")
  factor_box = (
    ((1 << left_bits) - 1) * ((1 << right_bits) - 1) + 1
  )
  if math.lcm(*normalized_moduli) < factor_box:
    raise ValueError("CRT moduli do not cover the complete factor box")
  circuit = _PortedArithmeticBuilder()
  fixed_left = _fixed_factor_bits(left_bits, left_bits)
  fixed_right = _fixed_factor_bits(right_bits, right_bits)

  def factor_word(side: str, bits: int, fixed: Mapping[int, int]):
    return tuple(
      fixed[bit] if bit in fixed else f"{side}{bit}"
      for bit in range(bits)
    )

  def bounded_word(maximum: int, prefix: str):
    weights = _bounded_unsigned_weights(maximum)
    variables = tuple(circuit.builder.auxiliary(prefix) for _ in weights)
    return variables, weights

  left_word = factor_word("p", left_bits, fixed_left)
  right_word = factor_word("q", right_bits, fixed_right)
  left_terms = tuple((value, 1 << bit)
                     for bit, value in enumerate(left_word))
  right_terms = tuple((value, 1 << bit)
                      for bit, value in enumerate(right_word))
  leaves = []
  for leaf_index, modulus in enumerate(normalized_moduli):
    left_quotient, left_quotient_weights = bounded_word(
      ((1 << left_bits) - 1) // modulus, f"cq{leaf_index}p"
    )
    right_quotient, right_quotient_weights = bounded_word(
      ((1 << right_bits) - 1) // modulus, f"cq{leaf_index}q"
    )
    left_residue, residue_weights = bounded_word(
      modulus - 1, f"cr{leaf_index}p"
    )
    right_residue, right_residue_weights = bounded_word(
      modulus - 1, f"cr{leaf_index}q"
    )
    _ported_weighted_equality(
      circuit,
      left_terms,
      tuple(zip(left_quotient, (
        modulus * weight for weight in left_quotient_weights
      ))) + tuple(zip(left_residue, residue_weights)),
    )
    _ported_weighted_equality(
      circuit,
      right_terms,
      tuple(zip(right_quotient, (
        modulus * weight for weight in right_quotient_weights
      ))) + tuple(zip(right_residue, right_residue_weights)),
    )
    product_terms: list[tuple[MappedVariable, int]] = []
    for first, first_weight in zip(left_residue, residue_weights):
      for second, second_weight in zip(
          right_residue, right_residue_weights
      ):
        product_terms.append((
          circuit.and_gate(first, second), first_weight * second_weight
        ))
    residue_target = target % modulus
    product_quotient_maximum = (
      ((modulus - 1) ** 2 - residue_target) // modulus
    )
    product_quotient, product_quotient_weights = bounded_word(
      product_quotient_maximum, f"ct{leaf_index}"
    )
    _ported_weighted_equality(
      circuit,
      product_terms,
      tuple(zip(product_quotient, (
        modulus * weight for weight in product_quotient_weights
      ))),
      right_constant=residue_target,
    )
    leaves.append({
      "modulus": modulus,
      "left_quotient": list(left_quotient),
      "left_quotient_weights": list(left_quotient_weights),
      "right_quotient": list(right_quotient),
      "right_quotient_weights": list(right_quotient_weights),
      "left_residue": list(left_residue),
      "residue_weights": list(residue_weights),
      "right_residue": list(right_residue),
      "right_residue_weights": list(right_residue_weights),
      "product_quotient": list(product_quotient),
      "product_quotient_weights": list(product_quotient_weights),
    })
  bqm = circuit.builder.bqm()
  degrees = {variable: bqm.degree(variable) for variable in bqm.variables}
  metadata = {
    "compiler": "carry-save-ported-crt",
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "left_radix": [1 << bit for bit in range(left_bits)],
    "right_radix": [1 << bit for bit in range(right_bits)],
    "left_word": list(left_word),
    "right_word": list(right_word),
    "moduli": list(normalized_moduli),
    "leaves": leaves,
    "operations": list(circuit.builder.operations),
    "maximum_degree": max(degrees.values(), default=0),
  }
  return bqm, metadata


def carry_save_crt_witness(
    metadata: Mapping[str, Any], left_value: int, right_value: int
) -> dict[Variable, int]:
  """Return the deterministic zero-energy sparse-CRT witness."""
  if left_value * right_value != int(metadata["target"]):
    raise ValueError("witness factors do not multiply to the target")
  left_bits, right_bits = map(int, metadata["factor_bits"])
  sample: dict[Variable, int] = {}
  for side, value, bits in (
      ("p", left_value, left_bits), ("q", right_value, right_bits)
  ):
    if value % 2 != 1 or value.bit_length() != bits:
      raise ValueError(f"{side} witness is not odd exact-width")
    for bit in range(1, bits - 1):
      sample[f"{side}{bit}"] = (value >> bit) & 1
  for leaf in metadata["leaves"]:
    modulus = int(leaf["modulus"])
    left_quotient, left_residue = divmod(left_value, modulus)
    right_quotient, right_residue = divmod(right_value, modulus)
    product_quotient = (
      left_residue * right_residue - int(metadata["target"]) % modulus
    ) // modulus
    for variables, weights, value in (
        (leaf["left_quotient"], leaf["left_quotient_weights"], left_quotient),
        (leaf["right_quotient"], leaf["right_quotient_weights"], right_quotient),
        (leaf["left_residue"], leaf["residue_weights"], left_residue),
        (leaf["right_residue"], leaf["right_residue_weights"], right_residue),
        (leaf["product_quotient"], leaf["product_quotient_weights"], product_quotient),
    ):
      sample.update(zip(variables, _encode_bounded_value(value, weights)))

  def value_of(variable: MappedVariable) -> int:
    return variable if isinstance(variable, int) else sample[variable]

  for operation in metadata["operations"]:
    kind = operation[0]
    if kind == "copy":
      _, source, destination = operation
      sample[destination] = value_of(source)
    elif kind == "and":
      _, first, second, output = operation
      sample[output] = value_of(first) * value_of(second)
    elif kind == "adder":
      _, inputs, summation, carry = operation
      total = sum(value_of(value) for value in inputs)
      sample[summation] = total & 1
      sample[carry] = total >> 1
    elif kind == "target_adder":
      _, inputs, target_bit, carry = operation
      total = sum(value_of(value) for value in inputs)
      if (total & 1) != target_bit:
        raise AssertionError("target adder witness has the wrong low bit")
      sample[carry] = total >> 1
    else:
      raise AssertionError(f"unknown sparse CRT operation {kind!r}")
  return sample


def _add_zero_auxiliary_qubo_certificate(
    builder: _QuboBuilder,
    variables: Sequence[Variable],
    coefficients: Sequence[int | float],
) -> None:
  """Add a conventional linear/pairwise/constant QUBO coefficient vector."""
  expected = len(variables) + len(variables) * (len(variables) - 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError("catalog certificate is not zero-auxiliary")
  index = 0
  for variable in variables:
    builder.add_linear(variable, coefficients[index])
    index += 1
  for first_index, first in enumerate(variables):
    for second in variables[first_index + 1:]:
      builder.add_quadratic(first, second, coefficients[index])
      index += 1
  builder.offset += coefficients[index]


def carry_save_catalog_crt_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    moduli: Sequence[int],
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile catalog CRT leaves with sparse binary-to-radix adapters.

  The compact ideal modular QUBO for each modulus is retained verbatim.
  Only the dense affine-square adapters are replaced by bounded-fanin
  carry-save equalities

  ``P = sum(L_i*l_i) + modulus*q_P`` and likewise for ``Q``.

  This is the selective hybrid needed for topology work: it avoids the full
  partial-product expansion of :func:`carry_save_crt_factoring_bqm` while
  separating every catalog coordinate from its arithmetic adapter by an
  exact unit-strength equality path.
  """
  from .factoring_qubo import get_qubo_ilp_mul_mod_n_eq_k

  if target <= 0 or left_bits < 2 or right_bits < 2:
    raise ValueError("positive target and factor widths >= 2 required")
  normalized_moduli = tuple(dict.fromkeys(map(int, moduli)))
  if not normalized_moduli or any(modulus < 2 for modulus in normalized_moduli):
    raise ValueError("CRT requires moduli >= 2")
  factor_box = ((1 << left_bits) - 1) * ((1 << right_bits) - 1) + 1
  if math.lcm(*normalized_moduli) < factor_box:
    raise ValueError("CRT moduli do not cover the complete factor box")

  circuit = _PortedArithmeticBuilder()
  fixed_left = _fixed_factor_bits(left_bits, left_bits)
  fixed_right = _fixed_factor_bits(right_bits, right_bits)

  def factor_word(side: str, bits: int, fixed: Mapping[int, int]):
    return tuple(
      fixed[bit] if bit in fixed else f"{side}{bit}"
      for bit in range(bits)
    )

  def bounded_word(maximum: int, prefix: str):
    weights = _bounded_unsigned_weights(maximum)
    variables = tuple(circuit.builder.auxiliary(prefix) for _ in weights)
    return variables, weights

  left_word = factor_word("p", left_bits, fixed_left)
  right_word = factor_word("q", right_bits, fixed_right)
  left_terms = tuple((value, 1 << bit)
                     for bit, value in enumerate(left_word))
  right_terms = tuple((value, 1 << bit)
                      for bit, value in enumerate(right_word))
  leaves: list[dict[str, Any]] = []
  for leaf_index, modulus in enumerate(normalized_moduli):
    encoding = get_qubo_ilp_mul_mod_n_eq_k(modulus, target % modulus)
    left_count, right_count = map(int, encoding[:2])
    left_weights = tuple(map(int, encoding[2]))
    right_weights = tuple(map(int, encoding[3]))
    if len(left_weights) != left_count or len(right_weights) != right_count:
      raise AssertionError("catalog radix width is inconsistent")
    # This direct nonnegative quotient lift needs every catalog word to fit
    # below every promised exact-width factor.  The selected low-modulus CRT
    # leaves satisfy this strongly; make the sufficiency condition explicit
    # instead of silently relying on the post-hoc known witness.
    if sum(left_weights) > (1 << (left_bits - 1)) + 1:
      raise ValueError(f"left catalog radix for {modulus} exceeds factor floor")
    if sum(right_weights) > (1 << (right_bits - 1)) + 1:
      raise ValueError(f"right catalog radix for {modulus} exceeds factor floor")
    code_left = tuple(
      circuit.builder.auxiliary(f"cl{leaf_index}p")
      for _ in range(left_count)
    )
    code_right = tuple(
      circuit.builder.auxiliary(f"cl{leaf_index}q")
      for _ in range(right_count)
    )
    code = code_left + code_right
    # Reserve the originals for the compact leaf.  Adapter consumption then
    # starts an equality-port path instead of increasing catalog-node degree.
    for variable in code:
      circuit.use(variable)
    _add_zero_auxiliary_qubo_certificate(
      circuit.builder, code, encoding[6]
    )

    left_quotient, left_quotient_weights = bounded_word(
      ((1 << left_bits) - 1) // modulus, f"ccq{leaf_index}p"
    )
    right_quotient, right_quotient_weights = bounded_word(
      ((1 << right_bits) - 1) // modulus, f"ccq{leaf_index}q"
    )
    _ported_weighted_equality(
      circuit,
      left_terms,
      tuple(zip(code_left, left_weights)) + tuple(zip(
        left_quotient,
        (modulus * weight for weight in left_quotient_weights),
      )),
    )
    _ported_weighted_equality(
      circuit,
      right_terms,
      tuple(zip(code_right, right_weights)) + tuple(zip(
        right_quotient,
        (modulus * weight for weight in right_quotient_weights),
      )),
    )
    zero_codes = tuple((int(left), int(right)) for left, right, *_ in encoding[5])
    def decode(raw: int, weights: Sequence[int]) -> int:
      return sum(
        weight for bit, weight in enumerate(weights) if raw >> bit & 1
      ) % modulus
    covered = {
      (decode(left, left_weights), decode(right, right_weights))
      for left, right in zero_codes
    }
    required = {
      (left, right)
      for left in range(modulus) for right in range(modulus)
      if left * right % modulus == target % modulus
    }
    if covered != required:
      raise ValueError(f"catalog leaf for {modulus} lacks semantic coverage")
    leaves.append({
      "modulus": modulus,
      "left_weights": list(left_weights),
      "right_weights": list(right_weights),
      "code_left": list(code_left),
      "code_right": list(code_right),
      "zero_codes": [list(pair) for pair in zero_codes],
      "left_quotient": list(left_quotient),
      "left_quotient_weights": list(left_quotient_weights),
      "right_quotient": list(right_quotient),
      "right_quotient_weights": list(right_quotient_weights),
    })

  bqm = circuit.builder.bqm()
  degrees = {variable: bqm.degree(variable) for variable in bqm.variables}
  metadata = {
    "compiler": "carry-save-catalog-crt",
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "left_radix": [1 << bit for bit in range(left_bits)],
    "right_radix": [1 << bit for bit in range(right_bits)],
    "left_word": list(left_word),
    "right_word": list(right_word),
    "moduli": list(normalized_moduli),
    "leaves": leaves,
    "operations": list(circuit.builder.operations),
    "maximum_degree": max(degrees.values(), default=0),
  }
  return bqm, metadata


def carry_save_catalog_crt_witness(
    metadata: Mapping[str, Any], left_value: int, right_value: int
) -> dict[Variable, int]:
  """Return a verified zero-energy witness for the catalog/carry hybrid."""
  if left_value * right_value != int(metadata["target"]):
    raise ValueError("witness factors do not multiply to the target")
  left_bits, right_bits = map(int, metadata["factor_bits"])
  sample: dict[Variable, int] = {}
  for side, value, bits in (
      ("p", left_value, left_bits), ("q", right_value, right_bits)
  ):
    if value % 2 != 1 or value.bit_length() != bits:
      raise ValueError(f"{side} witness is not odd exact-width")
    for bit in range(1, bits - 1):
      sample[f"{side}{bit}"] = (value >> bit) & 1

  def decoded(raw: int, weights: Sequence[int]) -> int:
    return sum(weight for bit, weight in enumerate(weights) if raw >> bit & 1)

  for leaf in metadata["leaves"]:
    modulus = int(leaf["modulus"])
    chosen = None
    for left_raw, right_raw in leaf["zero_codes"]:
      left_code = decoded(left_raw, leaf["left_weights"])
      right_code = decoded(right_raw, leaf["right_weights"])
      if (
          left_code <= left_value and right_code <= right_value
          and (left_value - left_code) % modulus == 0
          and (right_value - right_code) % modulus == 0
      ):
        chosen = (left_raw, right_raw, left_code, right_code)
        break
    if chosen is None:
      raise ValueError(
        f"catalog code for modulus {modulus} cannot be lifted into factor box"
      )
    left_raw, right_raw, left_code, right_code = chosen
    sample.update({
      variable: (left_raw >> bit) & 1
      for bit, variable in enumerate(leaf["code_left"])
    })
    sample.update({
      variable: (right_raw >> bit) & 1
      for bit, variable in enumerate(leaf["code_right"])
    })
    sample.update(zip(
      leaf["left_quotient"],
      _encode_bounded_value(
        (left_value - left_code) // modulus,
        leaf["left_quotient_weights"],
      ),
    ))
    sample.update(zip(
      leaf["right_quotient"],
      _encode_bounded_value(
        (right_value - right_code) // modulus,
        leaf["right_quotient_weights"],
      ),
    ))

  def value_of(variable: MappedVariable) -> int:
    return variable if isinstance(variable, int) else sample[variable]

  for operation in metadata["operations"]:
    kind = operation[0]
    if kind == "copy":
      _, source, destination = operation
      sample[destination] = value_of(source)
    elif kind == "and":
      _, first, second, output = operation
      sample[output] = value_of(first) * value_of(second)
    elif kind == "adder":
      _, inputs, summation, carry = operation
      total = sum(value_of(value) for value in inputs)
      sample[summation] = total & 1
      sample[carry] = total >> 1
    elif kind == "target_adder":
      _, inputs, target_bit, carry = operation
      total = sum(value_of(value) for value in inputs)
      if (total & 1) != target_bit:
        raise AssertionError("target adder witness has the wrong low bit")
      sample[carry] = total >> 1
    else:
      raise AssertionError(f"unknown catalog CRT operation {kind!r}")
  return sample


def _append_weighted_bit(
    columns: list[list[MappedVariable]],
    variable: MappedVariable,
    weight: int,
) -> None:
  if weight < 0:
    raise ValueError("weighted reducers require nonnegative weights")
  bit = 0
  while weight:
    if weight & 1:
      if bit >= len(columns):
        columns.extend([] for _ in range(bit + 1 - len(columns)))
      columns[bit].append(variable)
    weight >>= 1
    bit += 1


def _append_signed_weight(
    left_columns: list[list[MappedVariable]],
    right_columns: list[list[MappedVariable]],
    variable: MappedVariable,
    weight: int,
    *,
    side: str,
) -> None:
  """Route a coefficient through its minimum-weight signed-binary form.

  Negative signed digits are moved across the equality.  For example, a
  left-hand ``127*z`` becomes ``128*z`` on the left and ``z`` on the right.
  This is exact and usually much cheaper than seven positive bit copies.
  """
  if weight < 0 or side not in {"left", "right"}:
    raise ValueError("require a nonnegative weight and a valid equality side")
  bit = 0
  while weight:
    if weight & 1:
      digit = 2 - (weight & 3)
      destination = (
        left_columns
        if (side == "left") == (digit > 0)
        else right_columns
      )
      if bit >= len(destination):
        destination.extend([] for _ in range(bit + 1 - len(destination)))
      destination[bit].append(variable)
      weight -= digit
    weight >>= 1
    bit += 1


def _positive_sum_upper_bound(columns: Sequence[Sequence[MappedVariable]]) -> int:
  return sum(len(column) << bit for bit, column in enumerate(columns))


def high_band_radix_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    tile: RadixMultiplicationTile,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compose the certified ``9..15`` odd-band tile at arbitrary even width.

  An exact-width odd ``b``-bit factor, for even ``b``, has the base-four
  recoding

  ``P = A + sum(4**i * D_i)``, ``D_i in {9,11,13,15}``,

  where ``A = 2**(b-1)+1 - 9*(4**d-1)/3`` and ``d=(b-2)/2``.
  The tile's redundant first input is local to each digit product and is tied
  to the shared base-four digit by
  ``u0+u1+u2 = t0+2*t1``.  Thus contextual aliases remain available without
  making the represented factor depend on its counterpart.

  For the widths of present interest ``A <= 0``.  Expanding ``P*Q=N`` moves
  the two negative linear digit sums to the right-hand side, leaving two
  positive weighted sums.  Carry-save reducers expose both binary words and
  bitwise equality completes an exact nonnegative QUBO.
  """
  if target <= 0:
    raise ValueError("target must be positive")
  if left_bits < 4 or right_bits < 4:
    raise ValueError("high-band compilation requires factor widths >= 4")
  if left_bits % 2 or right_bits % 2:
    raise ValueError("current high-band recoder requires even factor widths")
  if target >= 1 << (left_bits + right_bits):
    raise ValueError("target exceeds the alias-free product range")
  if (
      tile.first_minimum != 9
      or tile.first_maximum != 15
      or tile.first_step != 2
      or tile.second_minimum != 9
      or tile.second_maximum != 15
      or tile.second_step != 2
      or tile.first_basis != (2, 2, 2)
      or tile.second_basis != (2, 4)
  ):
    raise ValueError("expected the certified 9..15 contextual odd-band tile")

  left_digits = (left_bits - 2) // 2
  right_digits = (right_bits - 2) // 2
  left_sum = (4 ** left_digits - 1) // 3
  right_sum = (4 ** right_digits - 1) // 3
  left_offset = (1 << (left_bits - 1)) + 1 - 9 * left_sum
  right_offset = (1 << (right_bits - 1)) + 1 - 9 * right_sum
  if left_offset > 0 or right_offset > 0:
    raise ValueError("positive affine offsets need a different sum orientation")

  builder = _QuboBuilder()
  rhs_constant = (
    target - left_offset * right_offset
    + (-right_offset) * 9 * left_sum
    + (-left_offset) * 9 * right_sum
  )
  if rhs_constant < 0:
    raise ValueError("recoded target produced a negative reducer constant")
  lhs_columns: list[list[MappedVariable]] = [[]]
  rhs_columns: list[list[MappedVariable]] = [[]]
  _append_signed_weight(
    lhs_columns, rhs_columns, 1, rhs_constant, side="right"
  )

  left_variables = tuple(f"p{bit}" for bit in range(1, left_bits - 1))
  right_variables = tuple(f"q{bit}" for bit in range(1, right_bits - 1))
  for digit in range(left_digits):
    coefficient = 4 ** digit
    _append_signed_weight(
      lhs_columns, rhs_columns, left_variables[2 * digit],
      (-right_offset) * 2 * coefficient,
      side="right",
    )
    _append_signed_weight(
      lhs_columns, rhs_columns, left_variables[2 * digit + 1],
      (-right_offset) * 4 * coefficient,
      side="right",
    )
  for digit in range(right_digits):
    coefficient = 4 ** digit
    _append_signed_weight(
      lhs_columns, rhs_columns, right_variables[2 * digit],
      (-left_offset) * 2 * coefficient,
      side="right",
    )
    _append_signed_weight(
      lhs_columns, rhs_columns, right_variables[2 * digit + 1],
      (-left_offset) * 4 * coefficient,
      side="right",
    )

  tile_records: list[dict[str, Any]] = []
  first_width = len(tile.first_basis)
  second_width = len(tile.second_basis)
  for left_digit in range(left_digits):
    for right_digit in range(right_digits):
      contextual = tuple(
        f"u{left_digit}_{right_digit}_{index}"
        for index in range(first_width)
      )
      canonical = (
        right_variables[2 * right_digit],
        right_variables[2 * right_digit + 1],
      )
      outputs = tuple(
        f"h{left_digit}_{right_digit}_o{index}"
        for index in range(len(tile.output_basis))
      )
      builder.add_mapped_dense_qubo(
        tile.coefficients, contextual + canonical + outputs
      )
      # Semantic adapter: 9+2*sum(u) = 9+2*t0+4*t1.
      builder.square(
        tuple((variable, 1) for variable in contextual)
        + (
          (left_variables[2 * left_digit], -1),
          (left_variables[2 * left_digit + 1], -2),
        )
      )
      multiplier = (4 ** left_digit) * (4 ** right_digit)
      for variable, weight in zip(outputs, tile.output_basis):
        _append_signed_weight(
          lhs_columns, rhs_columns, variable, multiplier * weight,
          side="left",
        )
      tile_records.append({
        "left_digit": left_digit,
        "right_digit": right_digit,
        "contextual_variables": list(contextual),
        "canonical_variables": list(canonical),
        "output_variables": list(outputs),
      })

  width = max(
    _positive_sum_upper_bound(lhs_columns),
    _positive_sum_upper_bound(rhs_columns),
  ).bit_length()
  lhs_word = _reduce_positive_weighted_sum(builder, lhs_columns, width)
  rhs_word = _reduce_positive_weighted_sum(builder, rhs_columns, width)
  for first, second in zip(lhs_word, rhs_word):
    _add_bit_equality(builder, first, second)

  metadata = {
    "compiler": "contextual-high-band-base4",
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "digit_semantics": [9, 11, 13, 15],
    "left_digits": left_digits,
    "right_digits": right_digits,
    "left_offset": left_offset,
    "right_offset": right_offset,
    "left_variables": list(left_variables),
    "right_variables": list(right_variables),
    "tile_records": tile_records,
    "operations": builder.operations,
    "reducer_width": width,
    "rhs_constant": rhs_constant,
    "lhs_word": list(lhs_word),
    "rhs_word": list(rhs_word),
    "output_basis": list(tile.output_basis),
  }
  return builder.bqm(), metadata


def high_band_radix_witness(
    metadata: Mapping[str, Any],
    tile: RadixMultiplicationTile,
    left_value: int,
    right_value: int,
) -> dict[Variable, int]:
  """Construct a zero-energy sample for the high-band block compiler."""
  if left_value * right_value != metadata["target"]:
    raise ValueError("witness factors do not multiply to the target")
  left_bits, right_bits = map(int, metadata["factor_bits"])
  for value, bits, name in (
      (left_value, left_bits, "left"),
      (right_value, right_bits, "right"),
  ):
    if value % 2 != 1 or value.bit_length() != bits:
      raise ValueError(f"{name} witness is not odd exact-width")

  sample: dict[Variable, int] = {}
  for variable in metadata["left_variables"]:
    bit = int(str(variable)[1:])
    sample[variable] = (left_value >> bit) & 1
  for variable in metadata["right_variables"]:
    bit = int(str(variable)[1:])
    sample[variable] = (right_value >> bit) & 1
  left_minimum = (1 << (left_bits - 1)) + 1
  right_minimum = (1 << (right_bits - 1)) + 1
  left_state = (left_value - left_minimum) // 2
  right_state = (right_value - right_minimum) // 2
  first_width = len(tile.first_basis)
  second_width = len(tile.second_basis)
  for record in metadata["tile_records"]:
    left_digit = (left_state >> (2 * record["left_digit"])) & 3
    right_digit = (right_state >> (2 * record["right_digit"])) & 3
    first = 9 + 2 * left_digit
    second = 9 + 2 * right_digit
    word = tile.zero_words[first, second]
    contextual = word[:first_width]
    canonical = word[first_width:first_width + second_width]
    outputs = word[first_width + second_width:]
    expected_canonical = (right_digit & 1, (right_digit >> 1) & 1)
    if tuple(canonical) != expected_canonical:
      raise AssertionError("tile's minimal second radix is not canonical")
    sample.update(zip(record["contextual_variables"], contextual))
    sample.update(zip(record["output_variables"], outputs))

  def bit_value(value: MappedVariable) -> int:
    return value if isinstance(value, int) else sample[value]

  for operation in metadata["operations"]:
    if operation[0] == "adder":
      _, inputs, summation, carry = operation
      value = sum(bit_value(item) for item in inputs)
      sample[summation] = value & 1
      sample[carry] = value >> 1
    elif operation[0] == "target_adder":
      _, inputs, target_bit, carry = operation
      value = sum(bit_value(item) for item in inputs)
      if (value & 1) != target_bit:
        raise AssertionError("witness misses a fixed reducer bit")
      sample[carry] = value >> 1
    else:
      raise AssertionError(f"unknown high-band operation {operation[0]!r}")
  return sample


def radix_block_factoring_bqm(
    target: int,
    left_bits: int,
    right_bits: int,
    tile: RadixMultiplicationTile,
    *,
    digit_bits: int = 4,
) -> tuple[dimod.BinaryQuadraticModel, dict[str, Any]]:
  """Compile ``P*Q=target`` by composing one full digit certificate.

  The tile must cover the complete unsigned digit range with ordinary binary
  input bases.  The product basis may be redundant.  Factors are restricted
  to odd exact-width integers by substituting their endpoint bits.
  """
  if target <= 0:
    raise ValueError("target must be positive")
  if digit_bits <= 0:
    raise ValueError("digit_bits must be positive")
  expected_basis = tuple(1 << bit for bit in range(digit_bits))
  maximum_digit = (1 << digit_bits) - 1
  if (
      tile.first_minimum != 0
      or tile.second_minimum != 0
      or tile.first_maximum != maximum_digit
      or tile.second_maximum != maximum_digit
      or tile.first_step != 1
      or tile.second_step != 1
      or tile.first_basis != expected_basis
      or tile.second_basis != expected_basis
  ):
    raise ValueError("compiler requires one full binary digit-by-digit tile")
  if target >= 1 << (left_bits + right_bits):
    raise ValueError("target exceeds the alias-free factor product range")

  left_digits = math.ceil(left_bits / digit_bits)
  right_digits = math.ceil(right_bits / digit_bits)
  padded_left = left_digits * digit_bits
  padded_right = right_digits * digit_bits
  fixed_left = _fixed_factor_bits(left_bits, padded_left)
  fixed_right = _fixed_factor_bits(right_bits, padded_right)
  builder = _QuboBuilder()

  def factor_variable(side: str, bit: int) -> MappedVariable:
    fixed = fixed_left if side == "p" else fixed_right
    return fixed[bit] if bit in fixed else f"{side}{bit}"

  columns: list[list[Variable]] = [
    [] for _ in range(padded_left + padded_right + 2)
  ]
  tile_records: list[dict[str, Any]] = []
  output_width = len(tile.output_basis)
  for left_digit in range(left_digits):
    for right_digit in range(right_digits):
      first = tuple(
        factor_variable("p", left_digit * digit_bits + bit)
        for bit in range(digit_bits)
      )
      second = tuple(
        factor_variable("q", right_digit * digit_bits + bit)
        for bit in range(digit_bits)
      )
      outputs = tuple(
        f"t{left_digit}_{right_digit}_o{index}"
        for index in range(output_width)
      )
      builder.add_mapped_dense_qubo(
        tile.coefficients, first + second + outputs
      )
      shift = digit_bits * (left_digit + right_digit)
      for variable, weight in zip(outputs, tile.output_basis):
        shifted = weight << shift
        bit = 0
        while shifted:
          if shifted & 1:
            columns[bit].append(variable)
          shifted >>= 1
          bit += 1
      tile_records.append({
        "left_digit": left_digit,
        "right_digit": right_digit,
        "first_variables": list(first),
        "second_variables": list(second),
        "output_variables": list(outputs),
      })

  # Carry-save reduction followed by a target-fixed ripple row.  Every tile
  # and every square is nonnegative, so the composed zero set is their exact
  # intersection.
  product_bits = padded_left + padded_right
  for column in range(product_bits):
    while len(columns[column]) > 2:
      inputs = tuple(columns[column].pop() for _ in range(3))
      summation, carry = builder.full_adder(inputs)
      assert summation is not None
      columns[column].append(summation)
      columns[column + 1].append(carry)

  ripple: Variable | None = None
  for column in range(product_bits):
    inputs = list(columns[column])
    if ripple is not None:
      inputs.append(ripple)
    bit = (target >> column) & 1
    if not inputs:
      if bit:
        raise AssertionError("empty product column cannot equal target one")
      ripple = None
      continue
    while len(inputs) > 3:
      group = tuple(inputs.pop() for _ in range(3))
      summation, carry = builder.full_adder(group)
      assert summation is not None
      inputs.append(summation)
      columns[column + 1].append(carry)
    _, ripple = builder.full_adder(tuple(inputs), bit)

  # No valid product reaches the padded overflow column.  Linear unit
  # penalties are exact because all these variables are Boolean.
  if ripple is not None:
    builder.add_linear(ripple, 1)
  for variable in columns[product_bits]:
    builder.add_linear(variable, 1)

  bqm = builder.bqm()
  metadata = {
    "target": target,
    "factor_bits": [left_bits, right_bits],
    "digit_bits": digit_bits,
    "left_digits": left_digits,
    "right_digits": right_digits,
    "padded_factor_bits": [padded_left, padded_right],
    "fixed_left_bits": fixed_left,
    "fixed_right_bits": fixed_right,
    "left_variables": [factor_variable("p", bit) for bit in range(padded_left)],
    "right_variables": [factor_variable("q", bit) for bit in range(padded_right)],
    "tile_records": tile_records,
    "operations": builder.operations,
    "output_basis": list(tile.output_basis),
  }
  return bqm, metadata


def radix_block_witness(
    metadata: Mapping[str, Any],
    tile: RadixMultiplicationTile,
    left_value: int,
    right_value: int,
) -> dict[Variable, int]:
  """Construct a zero-energy sample for a known factor pair."""
  if left_value * right_value != metadata["target"]:
    raise ValueError("witness factors do not multiply to the target")
  sample: dict[Variable, int] = {}
  digit_bits = int(metadata["digit_bits"])
  for bit, variable in enumerate(metadata["left_variables"]):
    if not isinstance(variable, int):
      sample[variable] = (left_value >> bit) & 1
  for bit, variable in enumerate(metadata["right_variables"]):
    if not isinstance(variable, int):
      sample[variable] = (right_value >> bit) & 1
  mask = (1 << digit_bits) - 1
  for record in metadata["tile_records"]:
    first = (left_value >> (digit_bits * record["left_digit"])) & mask
    second = (right_value >> (digit_bits * record["right_digit"])) & mask
    code = tile.zero_codes[first, second]
    sample.update(zip(record["output_variables"], code))
  for operation in metadata["operations"]:
    if operation[0] == "adder":
      _, inputs, summation, carry = operation
      value = sum(sample[item] for item in inputs)
      sample[summation] = value & 1
      sample[carry] = value >> 1
    elif operation[0] == "target_adder":
      _, inputs, target_bit, carry = operation
      value = sum(sample[item] for item in inputs)
      if (value & 1) != target_bit:
        raise AssertionError("tile witness does not match the fixed target")
      sample[carry] = value >> 1
    else:
      raise AssertionError(f"unknown block operation {operation[0]!r}")
  return sample
