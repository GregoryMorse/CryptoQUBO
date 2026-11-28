"""Solver-free QUBO constructions for fixed-width integer multiplication.

The main result in this module is a width-independent transition tile for
unsigned 2-by-k multiplication.  Summing that tile over the multiplier
columns gives an ideal QUBO with exactly ``2*k - 3`` auxiliary variables.
Neither the coefficients nor the auxiliary functions require SAT, LP, or MILP.

The proof is finite: four multiplicand-specific carry potentials make every
reduced transition nonnegative, the potentials telescope between columns, and
a four-state reachability check excludes every invalid zero-cost path whose
final potential is zero.
"""

from __future__ import annotations

from dataclasses import dataclass
import itertools
from typing import Callable, Sequence


__all__ = [
  "ExistentialBandRadixMultiplicationProblem",
  "ExistentialRadixMultiplicationProblem",
  "MultiplicationQuboEncoding",
  "evaluate_qubo_encoding",
  "folded_product_basis",
  "make_coefficient_two_full_adder_relation",
  "make_product_full_adder_relation",
  "make_rectangular_multiplication_relation",
  "partial_product_output_basis",
  "partial_product_radix_qubo",
  "coefficient_two_full_adder_qubo",
  "coefficient_two_product_full_adder_qubo",
  "product_full_adder_qubo",
  "split_msb_basis",
  "odd_exact_width_basis",
  "specialize_fixed_output_qubo",
  "two_by_k_carry_qubo",
  "two_by_k_direct_qubo_coefficients",
  "two_by_k_multiplication_carry_masks",
  "verify_two_by_k_tile_certificate",
]


def odd_exact_width_basis(
    bits: int, residual_basis: Sequence[int] | None = None
) -> tuple[int, tuple[int, ...]]:
  """Return an affine subset-sum radix for exact-width odd integers.

  The decoded factor is ``offset + sum(weight_i * bit_i)``.  With the
  default residual basis this is the ordinary binary representation of the
  free interior bits after fixing the least- and most-significant bits to
  one.  A redundant complete residual basis can be supplied to expose
  contextual state without enlarging the factor interval.

  For example, four-bit odd factors are represented as
  ``9 + 2*u0 + 4*u1``.  Replacing ``(1, 2)`` by the complete redundant
  residual basis ``(1, 1, 1)`` gives ``9 + 2*u0 + 2*u1 + 2*u2`` while still
  representing exactly ``{9, 11, 13, 15}``.
  """
  if bits < 2:
    raise ValueError("at least two factor bits are required")
  residual_maximum = (1 << (bits - 2)) - 1
  if residual_basis is None:
    residual_basis = tuple(1 << shift for shift in range(bits - 2))
  else:
    residual_basis = tuple(map(int, residual_basis))
  if any(weight <= 0 for weight in residual_basis):
    raise ValueError("residual radix weights must be positive")
  represented = {
    sum(bit * weight for bit, weight in zip(row, residual_basis))
    for row in itertools.product((0, 1), repeat=len(residual_basis))
  }
  expected = set(range(residual_maximum + 1))
  if represented != expected:
    raise ValueError(
      "residual basis must represent exactly every value from zero to "
      f"{residual_maximum}"
    )
  offset = (1 << (bits - 1)) + 1
  return offset, tuple(2 * weight for weight in residual_basis)


@dataclass(frozen=True)
class ExistentialBandRadixMultiplicationProblem:
  """Target-uniform multiplication on two affine arithmetic bands.

  Unlike a fixed-``N`` ideal-QUBO search, this relation contains every
  semantic product in both operand bands.  It therefore cannot obtain a
  spurious small certificate by first enumerating the factors of one target.
  The intended factoring specialization uses exact-width odd bands and a
  unique binary output basis; fixing those output bits to ``N`` then leaves a
  complete factoring Hamiltonian.

  Each input basis encodes the displacement from its minimum.  ``step``
  specifies the semantic arithmetic progression and the validation requires
  that the raw subset sums represent exactly that progression, with no
  out-of-band aliases.
  """

  first_minimum: int
  first_maximum: int
  first_step: int
  second_minimum: int
  second_maximum: int
  second_step: int
  first_basis: tuple[int, ...]
  second_basis: tuple[int, ...]
  output_basis: tuple[int, ...]

  def __post_init__(self) -> None:
    if self.first_step <= 0 or self.second_step <= 0:
      raise ValueError("operand steps must be positive")
    if (
        self.first_minimum > self.first_maximum
        or self.second_minimum > self.second_maximum
    ):
      raise ValueError("operand bands must be nonempty")
    if not self.output_basis:
      raise ValueError("output basis must be nonempty")
    if any(
        weight <= 0
        for weight in self.first_basis + self.second_basis + self.output_basis
    ):
      raise ValueError("radix weights must be positive")
    for minimum, maximum, step, basis, name in (
        (
          self.first_minimum, self.first_maximum, self.first_step,
          self.first_basis, "first operand",
        ),
        (
          self.second_minimum, self.second_maximum, self.second_step,
          self.second_basis, "second operand",
        ),
    ):
      expected = set(range(minimum, maximum + 1, step))
      represented = {
        minimum + sum(bit * weight for bit, weight in zip(row, basis))
        for row in itertools.product((0, 1), repeat=len(basis))
      }
      if represented != expected:
        missing = sorted(expected - represented)
        extra = sorted(represented - expected)
        raise ValueError(
          f"{name} radix does not encode exactly its arithmetic band; "
          f"missing={missing[:8]}, extra={extra[:8]}"
        )
    output_values = set(self._representatives(self.output_basis))
    missing_products = {
      first * second
      for first in self.first_values
      for second in self.second_values
    } - output_values
    if missing_products:
      raise ValueError(
        f"output basis misses products {sorted(missing_products)[:16]}"
      )

  @property
  def first_values(self) -> tuple[int, ...]:
    return tuple(range(
      self.first_minimum, self.first_maximum + 1, self.first_step
    ))

  @property
  def second_values(self) -> tuple[int, ...]:
    return tuple(range(
      self.second_minimum, self.second_maximum + 1, self.second_step
    ))

  @property
  def n(self) -> int:
    return (
      len(self.first_basis) + len(self.second_basis) + len(self.output_basis)
    )

  @staticmethod
  def _representatives(
      basis: Sequence[int], offset: int = 0
  ) -> dict[int, tuple[tuple[int, ...], ...]]:
    result: dict[int, list[tuple[int, ...]]] = {}
    for bits in itertools.product((0, 1), repeat=len(basis)):
      value = offset + sum(
        bit * weight for bit, weight in zip(bits, basis)
      )
      result.setdefault(value, []).append(bits)
    return {value: tuple(rows) for value, rows in result.items()}

  def values(self, original: Sequence[int | bool]) -> tuple[int, int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    first_end = len(self.first_basis)
    second_end = first_end + len(self.second_basis)
    return (
      self.first_minimum + sum(
        int(bit) * weight
        for bit, weight in zip(original[:first_end], self.first_basis)
      ),
      self.second_minimum + sum(
        int(bit) * weight
        for bit, weight in zip(
          original[first_end:second_end], self.second_basis
        )
      ),
      sum(
        int(bit) * weight
        for bit, weight in zip(original[second_end:], self.output_basis)
      ),
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    first, second, output = self.values(original)
    return (
      first in self.first_values
      and second in self.second_values
      and output == first * second
    )

  def semantic_groups(self) -> dict[
      tuple[int, int, int], tuple[tuple[int, ...], ...]
  ]:
    first = self._representatives(self.first_basis, self.first_minimum)
    second = self._representatives(
      self.second_basis, self.second_minimum
    )
    output = self._representatives(self.output_basis)
    return {
      (first_value, second_value, first_value * second_value): tuple(
        first_bits + second_bits + output_bits
        for first_bits in first[first_value]
        for second_bits in second[second_value]
        for output_bits in output[first_value * second_value]
      )
      for first_value in self.first_values
      for second_value in self.second_values
    }


def split_msb_basis(bits: int, split: int = 1) -> tuple[int, ...]:
  """Return binary weights with the most-significant weight split in two.

  For example, ``split_msb_basis(3) == (1, 1, 2, 3)``.  The basis has one
  redundant visible coordinate, still sums to ``2**bits - 1``, and covers
  the entire unsigned ``bits``-bit interval.
  """
  if bits < 2:
    raise ValueError("at least two bits are required")
  most_significant = 1 << (bits - 1)
  if not 1 <= split < most_significant:
    raise ValueError("split must lie strictly inside the MSB weight")
  return tuple(sorted((
    *(1 << shift for shift in range(bits - 1)),
    split,
    most_significant - split,
  )))


def folded_product_basis(bits: int) -> tuple[int, ...]:
  """Return the tight ``2*bits``-weight product basis folded at ``q - 1``.

  With ``q = 2**bits - 1``, the two binary subwords decode a product as
  ``p + (q - 1) * t`` for ``0 <= p, t <= q``.  Consequently the weights sum
  exactly to ``q**2``.  The 3-bit instance is
  ``(1, 2, 4, 6, 12, 24)`` and is the product radix used by the current
  zero-auxiliary multiplication-core frontier.
  """
  if bits < 2:
    raise ValueError("at least two bits are required")
  fold = (1 << bits) - 2
  return tuple(
    (1 << shift) for shift in range(bits)
  ) + tuple(fold << shift for shift in range(bits))


@dataclass(frozen=True)
class ExistentialRadixMultiplicationProblem:
  """Existential radix graph of bounded unsigned multiplication.

  Each of the two operands and the product may have redundant raw Boolean
  representations.  One representative of every semantic triple
  ``(x, y, x*y)`` must be a ground state; all raw words decoding to any other
  triple must be separated.  This is the non-modular analogue of the radix
  codebooks used by the CRT catalog.
  """

  first_maximum: int
  second_maximum: int
  first_basis: tuple[int, ...]
  second_basis: tuple[int, ...]
  output_basis: tuple[int, ...]

  def __post_init__(self) -> None:
    if self.first_maximum < 0 or self.second_maximum < 0:
      raise ValueError("operand maxima must be nonnegative")
    if not self.first_basis or not self.second_basis or not self.output_basis:
      raise ValueError("all three radix bases must be nonempty")
    if any(
        weight <= 0
        for weight in self.first_basis + self.second_basis + self.output_basis
    ):
      raise ValueError("radix weights must be positive")
    required = (
      (self.first_maximum, self.first_basis, "first operand"),
      (self.second_maximum, self.second_basis, "second operand"),
      (
        self.first_maximum * self.second_maximum,
        self.output_basis,
        "output",
      ),
    )
    for maximum, basis, name in required:
      covered = {
        sum(bit * weight for bit, weight in zip(bits, basis))
        for bits in itertools.product((0, 1), repeat=len(basis))
      }
      missing = set(range(maximum + 1)) - covered
      if missing:
        raise ValueError(f"{name} basis misses values {sorted(missing)}")

  @property
  def n(self) -> int:
    return (
      len(self.first_basis) + len(self.second_basis) + len(self.output_basis)
    )

  @staticmethod
  def _decode(bits: Sequence[int | bool], basis: Sequence[int]) -> int:
    return sum(int(bit) * weight for bit, weight in zip(bits, basis))

  def values(self, original: Sequence[int | bool]) -> tuple[int, int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    first_end = len(self.first_basis)
    second_end = first_end + len(self.second_basis)
    return (
      self._decode(original[:first_end], self.first_basis),
      self._decode(original[first_end:second_end], self.second_basis),
      self._decode(original[second_end:], self.output_basis),
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    first, second, output = self.values(original)
    return (
      first <= self.first_maximum
      and second <= self.second_maximum
      and output == first * second
    )

  @staticmethod
  def _representatives(
      basis: Sequence[int], maximum: int
  ) -> tuple[tuple[tuple[int, ...], ...], ...]:
    rows = [[] for _ in range(maximum + 1)]
    for bits in itertools.product((0, 1), repeat=len(basis)):
      value = sum(bit * weight for bit, weight in zip(bits, basis))
      if value <= maximum:
        rows[value].append(bits)
    return tuple(tuple(group) for group in rows)

  def semantic_groups(self) -> dict[
      tuple[int, int, int], tuple[tuple[int, ...], ...]
  ]:
    first_rows = self._representatives(
      self.first_basis, self.first_maximum
    )
    second_rows = self._representatives(
      self.second_basis, self.second_maximum
    )
    output_rows = self._representatives(
      self.output_basis, self.first_maximum * self.second_maximum
    )
    return {
      (first, second, first * second): tuple(
        first_bits + second_bits + output_bits
        for first_bits in first_rows[first]
        for second_bits in second_rows[second]
        for output_bits in output_rows[first * second]
      )
      for first in range(self.first_maximum + 1)
      for second in range(self.second_maximum + 1)
    }


@dataclass(frozen=True)
class FullRangeRadixMultiplicationProblemV2:
  """Exact integer multiplication using redundant subset-sum words.

  The two factor bases define the complete unsigned factor intervals.  The
  output basis may extend past the largest product, but it must represent
  every actual product.  Duplicate raw words are existential alternatives:
  each semantic triple ``(x, y, x*y)`` needs one zero-energy representative.
  """

  first_basis: tuple[int, ...]
  second_basis: tuple[int, ...]
  product_basis: tuple[int, ...]

  def __post_init__(self) -> None:
    bases = (self.first_basis, self.second_basis, self.product_basis)
    if any(not basis for basis in bases):
      raise ValueError("all three radix bases must be nonempty")
    if any(weight <= 0 for basis in bases for weight in basis):
      raise ValueError("radix weights must be positive")
    for name, basis in zip(("first", "second"), bases[:2]):
      represented = self._representatives(basis)
      missing = set(range(sum(basis) + 1)) - set(represented)
      if missing:
        raise ValueError(f"{name} basis misses values {sorted(missing)}")
    output_values = self._representatives(self.product_basis)
    missing_products = {
      first * second
      for first in range(sum(self.first_basis) + 1)
      for second in range(sum(self.second_basis) + 1)
    } - set(output_values)
    if missing_products:
      raise ValueError(
        f"product basis misses values {sorted(missing_products)}"
      )

  @staticmethod
  def _representatives(
      basis: Sequence[int],
  ) -> dict[int, tuple[tuple[int, ...], ...]]:
    result: dict[int, list[tuple[int, ...]]] = {}
    for bits in itertools.product((0, 1), repeat=len(basis)):
      value = sum(bit * weight for bit, weight in zip(bits, basis))
      result.setdefault(value, []).append(tuple(bits))
    return {value: tuple(rows) for value, rows in result.items()}

  @property
  def n(self) -> int:
    return (
      len(self.first_basis)
      + len(self.second_basis)
      + len(self.product_basis)
    )

  def values(self, original: Sequence[int | bool]) -> tuple[int, int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    first_end = len(self.first_basis)
    second_end = first_end + len(self.second_basis)
    return (
      sum(
        int(bit) * weight
        for bit, weight in zip(original[:first_end], self.first_basis)
      ),
      sum(
        int(bit) * weight
        for bit, weight in zip(
          original[first_end:second_end], self.second_basis
        )
      ),
      sum(
        int(bit) * weight
        for bit, weight in zip(original[second_end:], self.product_basis)
      ),
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    first, second, product = self.values(original)
    return first * second == product

  def semantic_groups(self) -> dict[
      tuple[int, int, int], tuple[tuple[int, ...], ...]
  ]:
    first = self._representatives(self.first_basis)
    second = self._representatives(self.second_basis)
    output = self._representatives(self.product_basis)
    return {
      (first_value, second_value, first_value * second_value): tuple(
        first_bits + second_bits + output_bits
        for first_bits in first[first_value]
        for second_bits in second[second_value]
        for output_bits in output[first_value * second_value]
      )
      for first_value in range(sum(self.first_basis) + 1)
      for second_value in range(sum(self.second_basis) + 1)
    }


@dataclass(frozen=True)
class FullRangeRadixMultiplicationProblemV3:
  """Exact unsigned multiplication with redundant subset-sum radices.

  Each basis bit contributes its positive integer weight.  Duplicate raw
  representations are existential: for every semantic triple ``(x, y, x*y)``
  at least one combined word must have zero energy, while other valid aliases
  need only remain nonnegative.  This is the non-modular analogue of the CRT
  residue codebooks and exposes radix freedom without counting it as a hidden
  auxiliary label.
  """

  left_basis: tuple[int, ...]
  right_basis: tuple[int, ...]
  output_basis: tuple[int, ...]

  def __post_init__(self) -> None:
    bases = (self.left_basis, self.right_basis, self.output_basis)
    if any(not basis for basis in bases):
      raise ValueError("all multiplication radices must be nonempty")
    if any(weight <= 0 for basis in bases for weight in basis):
      raise ValueError("radix weights must be positive")
    left = self._representatives(self.left_basis)
    right = self._representatives(self.right_basis)
    output = self._representatives(self.output_basis)
    missing_left = set(range(sum(self.left_basis) + 1)) - set(left)
    missing_right = set(range(sum(self.right_basis) + 1)) - set(right)
    if missing_left or missing_right:
      raise ValueError("input radices must cover their full integer ranges")
    products = {
      first * second for first in left for second in right
    }
    missing_products = products - set(output)
    if missing_products:
      raise ValueError(
        f"output radix misses products {sorted(missing_products)[:16]}"
      )

  @staticmethod
  def _representatives(
      basis: Sequence[int],
  ) -> dict[int, tuple[tuple[int, ...], ...]]:
    representatives: dict[int, list[tuple[int, ...]]] = {}
    for bits in itertools.product((0, 1), repeat=len(basis)):
      value = sum(bit * weight for bit, weight in zip(bits, basis))
      representatives.setdefault(value, []).append(bits)
    return {
      value: tuple(rows) for value, rows in representatives.items()
    }

  @property
  def n(self) -> int:
    return (
      len(self.left_basis)
      + len(self.right_basis)
      + len(self.output_basis)
    )

  def residues(self, original: Sequence[int | bool]) -> tuple[int, int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    left_end = len(self.left_basis)
    right_end = left_end + len(self.right_basis)
    return (
      sum(
        int(bit) * weight
        for bit, weight in zip(original[:left_end], self.left_basis)
      ),
      sum(
        int(bit) * weight
        for bit, weight in zip(
          original[left_end:right_end], self.right_basis
        )
      ),
      sum(
        int(bit) * weight
        for bit, weight in zip(original[right_end:], self.output_basis)
      ),
    )

  def values(self, original: Sequence[int | bool]) -> tuple[int, int, int]:
    """Alias matching the ordinary integer-multiplication terminology."""
    return self.residues(original)

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    left, right, output = self.residues(original)
    return left * right == output

  def semantic_groups(self) -> dict[
      tuple[int, int, int], tuple[tuple[int, ...], ...]
  ]:
    left = self._representatives(self.left_basis)
    right = self._representatives(self.right_basis)
    output = self._representatives(self.output_basis)
    return {
      (first, second, first * second): tuple(
        left_bits + right_bits + output_bits
        for left_bits in left[first]
        for right_bits in right[second]
        for output_bits in output[first * second]
      )
      for first in range(sum(self.left_basis) + 1)
      for second in range(sum(self.right_basis) + 1)
    }


@dataclass(frozen=True)
class MultiplicationQuboEncoding:
  """A constructive ideal-QUBO result in CryptoQUBO coefficient order."""

  n: int
  nsubs: int
  coefficients: tuple[int, ...]
  substitutions: tuple[int, ...]
  status: str = "sat"
  coefficients_integral: bool = True
  message: str = ""


def specialize_fixed_output_qubo(
    coefficients: Sequence[int | float],
    input_variables: int,
    output_word: Sequence[int | bool],
) -> tuple[int | float, ...]:
  """Substitute a compile-time product code into a dense Boolean QUBO.

  Variables are ordered as all operand-radix coordinates followed by the
  output coordinates.  Coefficients use the repository order: linear terms,
  lexicographic pairs, then the constant.  The result contains only the
  operand variables.  This specialization is safe for a target-uniform
  multiplication certificate when ``output_word`` is determined solely by
  the target integer, not by either factor representation.
  """
  output_word = tuple(map(int, output_word))
  if any(bit not in (0, 1) for bit in output_word):
    raise ValueError("output word must be Boolean")
  variables = input_variables + len(output_word)
  expected = variables + variables * (variables - 1) // 2 + 1
  if input_variables < 0 or len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients")
  linear = list(coefficients[:variables])
  pair: dict[tuple[int, int], int | float] = {}
  position = variables
  for first in range(variables):
    for second in range(first + 1, variables):
      pair[first, second] = coefficients[position]
      position += 1
  constant = coefficients[position]
  fixed = {
    input_variables + index: bit
    for index, bit in enumerate(output_word)
  }
  reduced_linear = linear[:input_variables]
  for first in range(input_variables):
    reduced_linear[first] += sum(
      pair[first, second] * bit for second, bit in fixed.items()
    )
  reduced_constant = constant + sum(
    linear[index] * bit for index, bit in fixed.items()
  ) + sum(
    pair[first, second] * fixed[first] * fixed[second]
    for first in fixed for second in fixed if first < second
  )
  return tuple((
    *reduced_linear,
    *(
      pair[first, second]
      for first in range(input_variables)
      for second in range(first + 1, input_variables)
    ),
    reduced_constant,
  ))


def make_rectangular_multiplication_relation(
    first_bits: int, second_bits: int
) -> Callable[..., bool]:
  """Return the big-endian graph relation for unsigned multiplication."""
  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  product_bits = first_bits + second_bits

  def relation(*values: int | bool) -> bool:
    expected = 2 * product_bits
    if len(values) != expected:
      raise TypeError(f"expected {expected} arguments, got {len(values)}")
    first = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[:first_bits], reversed(range(first_bits))
      )
    )
    second = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[first_bits:product_bits], reversed(range(second_bits))
      )
    )
    product = sum(
      int(bit) << shift
      for bit, shift in zip(
        values[product_bits:], reversed(range(product_bits))
      )
    )
    return first * second == product

  return relation


def make_product_full_adder_relation() -> Callable[..., bool]:
  """Return the exposed compressor relation ``p + q + a*b = s + 2*c``.

  Unlike a gate-by-gate construction, the fresh partial product ``a*b`` is
  absorbed directly into a full-adder state transition.  All six variables
  are visible circuit wires; the relation needs no QUBO auxiliary.
  """

  def relation(
      p: int | bool,
      q: int | bool,
      a: int | bool,
      b: int | bool,
      s: int | bool,
      carry: int | bool,
  ) -> bool:
    return int(p) + int(q) + int(a) * int(b) == int(s) + 2 * int(carry)

  return relation


def make_coefficient_two_full_adder_relation() -> Callable[..., bool]:
  """Return ``a+b+c=s+2*t`` with a duplicated carry ``u=t``.

  The duplicate is not hidden solver state.  It is a routed copy which makes
  an integer coefficient-two ideal QUBO possible; the ordinary five-wire
  full-adder relation has no such QUBO inside the same coefficient box.
  """

  def relation(
      a: int | bool,
      b: int | bool,
      c: int | bool,
      summation: int | bool,
      carry: int | bool,
      carry_copy: int | bool,
  ) -> bool:
    return (
      int(carry) == int(carry_copy)
      and int(a) + int(b) + int(c)
      == int(summation) + 2 * int(carry)
    )

  return relation


def coefficient_two_full_adder_qubo() -> MultiplicationQuboEncoding:
  """Return an exact integer max-Q-two duplicated-carry full adder.

  In variable order ``(a,b,c,s,t,u)``, the zero set is exactly

  ``a+b+c = s+2*t`` and ``u=t``.

  Duplicating only the carry is sufficient.  Every coefficient belongs to
  ``{-2,-1,0,1,2}``, making this a local primitive for a routed sparse
  arithmetic circuit.  The certificate was found as a bounded integer LP
  and is exhaustively verified by the test suite.
  """
  return MultiplicationQuboEncoding(
    n=6,
    nsubs=0,
    coefficients=(
      # Linear: a, b, c, s, t, u.
      1, 1, 1, 1, 2, 2,
      # Lexicographic pairs.
      2, 2, -2, -2, -2,
      2, -2, -2, -2,
      -2, -2, -2,
      2, 2,
      0,
      # Constant.
      0,
    ),
    substitutions=(),
    message="duplicated-carry full adder with integer max-Q=2",
  )


def coefficient_two_product_full_adder_qubo() -> MultiplicationQuboEncoding:
  """Return a max-Q-two compressor for ``p+q+a*b=s+2*c``.

  The six semantic wires are ordered ``(p,q,a,b,s,c)``.  The three local
  witnesses are ``(z,w,u)=(a*b,a*b,c)``.  Exposing two product copies and a
  second carry copy is sufficient for an exact integer QUBO whose complete
  coefficient alphabet is bounded by two.  In the displayed gauge the
  multiplicand wires ``a`` and ``b`` have zero linear bias, which is the key
  property needed to fan them out across a multiplication array without
  accumulating local fields.
  """
  relation = make_product_full_adder_relation()
  rows = tuple(itertools.product((0, 1), repeat=6))
  product_mask = sum(
    (int(row[2] and row[3]) << index)
    for index, row in enumerate(rows)
  )
  carry_mask = sum(
    (int(row[5]) << index) for index, row in enumerate(rows)
  )
  return MultiplicationQuboEncoding(
    n=6,
    nsubs=3,
    coefficients=(
      # Original linear: p, q, a, b, s, c.
      1, 1, 0, 0, 1, 2,
      # Original-original pairs.
      2, 0, 0, -2, -2,
      0, 0, -2, -2,
      1, 0, 0,
      0, 0,
      2,
      # Original/auxiliary pairs, grouped by z, w, u.
      1, 1, -1, -1, -1, 0,
      1, 1, -1, -1, -1, -2,
      -2, -2, 0, 0, 2, 0,
      # Auxiliary linear and auxiliary pairs.
      2, 2, 2,
      0, -2, 0,
      # Constant.
      0,
    ),
    substitutions=(product_mask, product_mask, carry_mask),
    message=(
      "duplicated-product/duplicated-carry compressor with integer max-Q=2"
    ),
  )


def product_full_adder_qubo() -> MultiplicationQuboEncoding:
  """Return a zero-auxiliary QUBO for ``p + q + a*b = s + 2*c``.

  The coefficient order is ``(p, q, a, b, s, c)``, followed by lexicographic
  pairs and the constant.  The largest absolute coefficient is ten.  This
  small tile was exactified after LP synthesis and is exhaustively checked by
  the test suite; it is intended as a reusable multiplication-column rewrite.
  """
  return MultiplicationQuboEncoding(
    n=6,
    nsubs=0,
    coefficients=(
      1, 1, 0, 0, 3, 10,
      4, 2, 2, -4, -8,
      2, 2, -4, -8,
      1, -2, -4,
      -2, -4,
      8,
      0,
    ),
    substitutions=(),
    message="zero-auxiliary product/full-adder compressor",
  )


def partial_product_output_basis(
    first_bits: int, second_bits: int
) -> tuple[int, ...]:
  """Return one exposed radix coordinate per binary partial product."""
  if first_bits <= 0 or second_bits <= 0:
    raise ValueError("factor widths must be positive")
  return tuple(
    1 << (first_shift + second_shift)
    for first_shift, second_shift in sorted(
      itertools.product(range(first_bits), range(second_bits)),
      key=lambda pair: (sum(pair), pair),
    )
  )


def partial_product_radix_qubo(
    first_bits: int, second_bits: int
) -> tuple[ExistentialRadixMultiplicationProblem, MultiplicationQuboEncoding]:
  """Construct a solver-free zero-auxiliary radix multiplication QUBO.

  The operands are LSB-first binary.  Each output coordinate ``z[i,j]`` has
  radix weight ``2**(i+j)`` and is constrained by the standard nonnegative
  product penalty

  ``x[i]*y[j] - 2*x[i]*z[i,j] - 2*y[j]*z[i,j] + 3*z[i,j]``.

  Thus the construction uses ``first_bits*second_bits`` exposed product
  coordinates, has coefficients bounded by three, and has no hidden QUBO
  auxiliaries.  It is a practical small-width upper bound and a warm-start
  scaffold for attempts to compress several exposed coordinates into one.
  """
  output_basis = partial_product_output_basis(first_bits, second_bits)
  first_basis = tuple(1 << shift for shift in range(first_bits))
  second_basis = tuple(1 << shift for shift in range(second_bits))
  problem = ExistentialRadixMultiplicationProblem(
    (1 << first_bits) - 1,
    (1 << second_bits) - 1,
    first_basis,
    second_basis,
    output_basis,
  )
  total = problem.n
  linear = [0] * total
  quadratic = [[0] * total for _ in range(total)]
  output_start = first_bits + second_bits
  product_pairs = sorted(
    itertools.product(range(first_bits), range(second_bits)),
    key=lambda pair: (sum(pair), pair),
  )
  for output_offset, (first, second) in enumerate(product_pairs):
    output = output_start + output_offset
    linear[output] += 3
    for left, right, value in (
        (first, first_bits + second, 1),
        (first, output, -2),
        (first_bits + second, output, -2),
    ):
      quadratic[min(left, right)][max(left, right)] += value
  coefficients = tuple(linear) + tuple(
    quadratic[first][second]
    for first in range(total)
    for second in range(first + 1, total)
  ) + (0,)
  return problem, MultiplicationQuboEncoding(
    n=total,
    nsubs=0,
    coefficients=coefficients,
    substitutions=(),
    message=(
      "solver-free exposed partial-product radix construction; "
      f"variables={total}, auxiliaries=0"
    ),
  )


def evaluate_qubo_encoding(
    coefficients: Sequence[int | float],
    original: Sequence[int | bool],
    auxiliary: Sequence[int | bool],
) -> float:
  """Evaluate the coefficient layout used by :mod:`qubo_encoding`.

  Terms are ordered as original linear, original pairs, original/auxiliary
  pairs grouped by auxiliary, auxiliary linear, auxiliary pairs, constant.
  """
  n, nsubs = len(original), len(auxiliary)
  expected = (n + nsubs) * (n + nsubs + 1) // 2 + 1
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} coefficients")
  position = 0
  energy = 0.0
  for value in original:
    energy += float(coefficients[position]) * int(value)
    position += 1
  for first in range(n):
    for second in range(first + 1, n):
      energy += (
        float(coefficients[position])
        * int(original[first])
        * int(original[second])
      )
      position += 1
  for auxiliary_value in auxiliary:
    for original_value in original:
      energy += (
        float(coefficients[position])
        * int(original_value)
        * int(auxiliary_value)
      )
      position += 1
  for value in auxiliary:
    energy += float(coefficients[position]) * int(value)
    position += 1
  for first in range(nsubs):
    for second in range(first + 1, nsubs):
      energy += (
        float(coefficients[position])
        * int(auxiliary[first])
        * int(auxiliary[second])
      )
      position += 1
  energy += float(coefficients[position])
  return energy


def two_by_k_multiplication_carry_masks(
    second_bits: int,
) -> tuple[int, ...]:
  """Return the ``2*k-3`` zero-witness carry truth tables.

  Rows use the original-variable order ``A, B, A*B`` with all three fields
  big-endian.  Multiplier columns are scanned least-significant first.  The
  first internal carry is Boolean; every later internal carry is in ``0..2``
  and stored as two ordinary binary bits.  The final carry is already present
  in the two most-significant product bits.
  """
  if second_bits < 2:
    raise ValueError("the 2-by-k construction requires k >= 2")
  first_bits = 2
  product_bits = first_bits + second_bits
  masks = [0] * (2 * second_bits - 3)
  for first in range(1 << first_bits):
    for second in range(1 << second_bits):
      row = int(
        f"{first:02b}{second:0{second_bits}b}"
        f"{first * second:0{product_bits}b}",
        2,
      )
      carry = 0
      auxiliary = []
      for column in range(second_bits):
        multiplier_bit = (second >> column) & 1
        carry = (first * multiplier_bit + carry) // 2
        if column == second_bits - 1:
          break
        if column == 0:
          auxiliary.append(carry)
        else:
          auxiliary.extend((carry & 1, (carry >> 1) & 1))
      if len(auxiliary) != len(masks):
        raise AssertionError("2-by-k carry-width accounting failed")
      for index, value in enumerate(auxiliary):
        masks[index] |= int(value) << row
  return tuple(masks)


# Coefficient order: constant, eight linear terms, then the 28 lexicographic
# pair terms.  Tile variables are
#
#   A_msb, A_lsb, B_j, C_in_lsb, C_in_msb,
#   Y_j, C_out_lsb, C_out_msb.
_TWO_BY_K_TILE_COEFFICIENTS = (
  0,
  0, 0, 0, 0, 5, 9, 9, 20,
  0, 7, 1, 1, -6, -8, -7,
  1, 2, 0, -2, 0, -4,
  3, 8, -8, -8, -16,
  5, -4, -1, -7,
  -6, -7, -14,
  6, 12,
  14,
)

# Indexed first by the two-bit multiplicand, then by the encoded carry 0..3.
_TWO_BY_K_CARRY_POTENTIALS = (
  (0, 1, 1, 12),
  (0, 2, 1, 9),
  (0, 0, 1, 5),
  (0, 0, 0, 1),
)


def _two_by_k_tile_energy(values: Sequence[int | bool]) -> int:
  if len(values) != 8:
    raise ValueError("the 2-by-k transition tile has eight variables")
  energy = _TWO_BY_K_TILE_COEFFICIENTS[0]
  position = 1
  for value in values:
    energy += _TWO_BY_K_TILE_COEFFICIENTS[position] * int(value)
    position += 1
  for first in range(8):
    for second in range(first + 1, 8):
      energy += (
        _TWO_BY_K_TILE_COEFFICIENTS[position]
        * int(values[first])
        * int(values[second])
      )
      position += 1
  if position != len(_TWO_BY_K_TILE_COEFFICIENTS):
    raise AssertionError("2-by-k tile coefficient count is inconsistent")
  return energy


def verify_two_by_k_tile_certificate() -> bool:
  """Verify the finite potential proof for every multiplier width.

  If ``R = tile + potential(carry_in) - potential(carry_out)``, all 256
  transitions for each multiplicand have ``R >= 0``.  Along a multiplier,
  potentials telescope.  The reachability check additionally proves that an
  invalid zero-reduced-cost path can never terminate at zero potential.
  """
  for first in range(4):
    potential = _TWO_BY_K_CARRY_POTENTIALS[first]
    zero_edges = []
    for carry_in, multiplier, output, carry_out in itertools.product(
        range(4), (0, 1), (0, 1), range(4)
    ):
      values = (
        (first >> 1) & 1,
        first & 1,
        multiplier,
        carry_in & 1,
        (carry_in >> 1) & 1,
        output,
        carry_out & 1,
        (carry_out >> 1) & 1,
      )
      reduced = (
        _two_by_k_tile_energy(values)
        + potential[carry_in]
        - potential[carry_out]
      )
      if reduced < 0:
        return False
      arithmetic = (
        carry_in <= 2
        and carry_out <= 2
        and first * multiplier + carry_in == output + 2 * carry_out
      )
      if reduced == 0:
        zero_edges.append((carry_in, carry_out, arithmetic))

    reachable = {(0, False)}
    while True:
      extended = set(reachable)
      for carry_in, bad in reachable:
        for edge_in, carry_out, arithmetic in zero_edges:
          if edge_in == carry_in:
            extended.add((carry_out, bad or not arithmetic))
      if extended == reachable:
        break
      reachable = extended
    if any(bad and potential[carry] == 0 for carry, bad in reachable):
      return False
  return True


def _assemble_two_by_k_coefficients(
    second_bits: int,
) -> tuple[int, int, tuple[int, ...]]:
  """Assemble the coefficients without materializing truth-table masks."""
  if second_bits < 2:
    raise ValueError("the 2-by-k construction requires k >= 2")
  if not verify_two_by_k_tile_certificate():
    raise AssertionError("the finite 2-by-k tile certificate failed")
  first_bits = 2
  product_bits = first_bits + second_bits
  n = 2 * product_bits
  nsubs = 2 * second_bits - 3
  total = n + nsubs
  linear = [0] * total
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def carry_variables(stage: int) -> tuple[int | None, int | None]:
    if stage == 0:
      return None, None
    if stage == second_bits:
      output_start = first_bits + second_bits
      return output_start + 1, output_start
    if stage == 1:
      return n, None
    start = 1 + 2 * (stage - 2)
    return n + start, n + start + 1

  tile = _TWO_BY_K_TILE_COEFFICIENTS
  for column in range(second_bits):
    carry_in = carry_variables(column)
    carry_out = carry_variables(column + 1)
    mapping = (
      0,
      1,
      first_bits + second_bits - 1 - column,
      carry_in[0],
      carry_in[1],
      n - 1 - column,
      carry_out[0],
      carry_out[1],
    )
    constant += tile[0]
    position = 1
    for variable in mapping:
      if variable is not None:
        linear[variable] += tile[position]
      position += 1
    for first in range(8):
      for second in range(first + 1, 8):
        coefficient = tile[position]
        position += 1
        first_variable = mapping[first]
        second_variable = mapping[second]
        if (
            coefficient == 0
            or first_variable is None
            or second_variable is None
        ):
          continue
        if first_variable == second_variable:
          linear[first_variable] += coefficient
        else:
          key = tuple(sorted((first_variable, second_variable)))
          pairs[key] = pairs.get(key, 0) + coefficient

  coefficients = (
    *linear[:n],
    *(pairs.get((first, second), 0)
      for first in range(n) for second in range(first + 1, n)),
    *(pairs.get((original, n + auxiliary), 0)
      for auxiliary in range(nsubs) for original in range(n)),
    *linear[n:],
    *(pairs.get((n + first, n + second), 0)
      for first in range(nsubs) for second in range(first + 1, nsubs)),
    constant,
  )
  expected = total * (total + 1) // 2 + 1
  if len(coefficients) != expected:
    raise AssertionError("assembled 2-by-k QUBO has the wrong dimension")
  return n, nsubs, tuple(coefficients)


def two_by_k_carry_qubo(second_bits: int) -> MultiplicationQuboEncoding:
  """Construct an ideal QUBO for unsigned 2-by-k multiplication.

  The auxiliary count is exactly ``2*k-3``.  One fixed 37-coefficient tile is
  summed over all multiplier columns, and the final carry aliases the two most
  significant product bits.  Correctness for every ``k >= 2`` follows from
  :func:`verify_two_by_k_tile_certificate`.

  This complete result includes integer truth-table masks for the carry
  witnesses, whose representation is necessarily exponential in the number
  of original bits.  Use :func:`two_by_k_direct_qubo_coefficients` when only
  the width-independent direct coefficient construction is needed.
  """
  n, nsubs, coefficients = _assemble_two_by_k_coefficients(second_bits)
  return MultiplicationQuboEncoding(
    n=n,
    nsubs=nsubs,
    coefficients=coefficients,
    substitutions=two_by_k_multiplication_carry_masks(second_bits),
    message=(
      "solver-free width-independent carry-tile construction; "
      f"auxiliaries={nsubs}"
    ),
  )


def two_by_k_direct_qubo_coefficients(second_bits: int) -> tuple[int, ...]:
  """Return the direct ``2*k-3`` QUBO coefficient vector in polynomial time.

  This path deliberately does not construct the exponentially represented
  carry truth-table masks.
  """
  return _assemble_two_by_k_coefficients(second_bits)[2]
