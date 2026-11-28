"""Direct and synthesized QUBOs for fixed-modulus relations.

There are two materially different problems in this module:

* ``A % modulus == target`` is a linear congruence.  Introducing a bounded
  quotient makes its residual linear, so one square gives a direct ideal QUBO.
* ``X * Y % modulus == target`` is bilinear.  Squaring its arithmetic residual
  would be quartic.  A direct one-hot construction is always available, while
  compact subset-sum residue encodings are treated as an existential codebook
  synthesis problem.

The existential semantics match the CRT factoring code: a residue may have
several bit representations, and the QUBO needs at least one zero-energy
representative of each valid semantic pair.  Duplicate representations are
not silently required to have zero energy.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from fractions import Fraction
import heapq
import itertools
import math
import time
from typing import Callable, Iterable, Mapping, Sequence


__all__ = [
  "AffineInverseCodebook",
  "AffineInversePermutationOptimization",
  "AffineModularMultiplicationProblem",
  "ExistentialModularMultiplicationProblem",
  "ExistentialModularSquareProblem",
  "ModularAuxiliaryParityCertificate",
  "ModularFarkasCertificate",
  "PrimeModularLinearSolution",
  "CompositeModularLinearSolution",
  "FullRankPowerTwoQuotient",
  "PrimeExponentProductEncoding",
  "PowerTwoExponentProductEncoding",
  "PrimeRadixLiftAnalysis",
  "RadixCarryGraph",
  "ModularQuadraticTrade",
  "ModularQuboEncoding",
  "canonical_modular_target",
  "canonical_unit_scaled_basis",
  "covering_residue_bases",
  "covering_residue_basis_orbits",
  "direct_codebook_modular_multiplication_qubo",
  "direct_linear_congruence_qubo",
  "direct_one_hot_modular_multiplication_qubo",
  "direct_prime_exponent_modular_multiplication_qubo",
  "direct_power_of_two_exponent_product_qubo",
  "direct_prime_power_top_gcd_product_qubo",
  "direct_power_of_two_unit_product_qubo",
  "direct_power_of_two_affine_unit_product_qubo",
  "direct_power_of_two_affine_unit_product_qubo_q2",
  "direct_power_of_two_wrapped_affine_unit_product_qubo",
  "direct_power_of_two_unit_product_qubo_q2",
  "direct_power_of_two_unit_product_qubo_q2_sparse",
  "direct_power_of_two_unit_product_qubo_q2_chart",
  "direct_prime_zero_product_qubo",
  "exact_one_auxiliary_parity_trade_certificate",
  "exact_modular_qubo_farkas_certificate",
  "find_balanced_coordinate_flip_trade",
  "find_balanced_coordinate_flip_trades",
  "find_disjoint_cycle_trade",
  "find_disjoint_subcube_trade",
  "find_disjoint_three_cycle_trade",
  "factor_affine_cube_histogram",
  "find_factored_affine_inverse_codebook",
  "find_paired_affine_inverse_codebook",
  "find_scaled_affine_inverse_codebook",
  "gap_free_subset_sum_bases",
  "lift_complete_integer_basis",
  "nearest_gap_free_subset_sum_bases",
  "gcd_class_retargeted_problem",
  "limited_integer_basis",
  "limited_residue_basis",
  "optimize_affine_inverse_permutation_anf",
  "prime_power_hensel_radix",
  "prime_power_place_radix",
  "qubo_energy",
  "analyze_prime_radix_lift",
  "recover_prime_radix_weights",
  "compile_full_rank_power_two_quotient",
  "solve_composite_modular_linear_system",
  "solve_power_of_two_modular_linear_system",
  "solve_prime_modular_linear_system",
  "synthesize_existential_modular_multiplication_qubo",
  "synthesize_existential_modular_multiplication_qubo_scipy",
  "synthesize_grouped_integer_existential_qubo",
  "synthesize_normalized_existential_modular_multiplication_qubo",
  "unit_retargeted_problem",
  "unit_retargeted_affine_problem",
  "verify_existential_modular_multiplication_qubo",
  "verify_affine_modular_multiplication_qubo",
]


@dataclass(frozen=True)
class ModularQuboEncoding:
  """QUBO coefficients in the ordering used by ``qubo_encoding.py``."""

  n: int
  nsubs: int
  coefficients: tuple[int | float, ...]
  status: str = "sat"
  message: str = ""
  zero_witnesses: tuple[
    tuple[tuple[int, int], tuple[int, ...], tuple[int, ...]], ...
  ] = ()
  candidate_zero_witnesses: tuple[
    tuple[tuple[int, int], tuple[int, ...], tuple[int, ...]], ...
  ] = ()
  # Large solver-free constructions may expose their naturally sparse BQM
  # without allocating the legacy O(n**2) coefficient tuple.  Each entry is
  # ``(left_index, right_index, coefficient)``; equal indices are linear.
  sparse_terms: tuple[
    tuple[int, int, int | float], ...
  ] = ()
  sparse_constant: int | float = 0


@dataclass(frozen=True)
class AffineModularMultiplicationProblem:
  """Fixed-modulus product relation in affine Boolean radix coordinates.

  Unlike :class:`ExistentialModularMultiplicationProblem`, each operand has a
  constant residue offset.  This matters for odd dyadic factors: their parity
  coordinate is identically one and is therefore an affine constant, not a
  logical variable.
  """

  modulus: int
  target: int
  left_offset: int
  left_basis: tuple[int, ...]
  right_offset: int
  right_basis: tuple[int, ...]
  _coverage_proved: bool = field(default=False, repr=False, compare=False)

  def __post_init__(self) -> None:
    if self.modulus < 2:
      raise ValueError("modulus must be at least two")
    if any(weight <= 0 for weight in self.left_basis + self.right_basis):
      raise ValueError("affine radix weights must be positive")
    object.__setattr__(self, "target", self.target % self.modulus)
    object.__setattr__(self, "left_offset", self.left_offset % self.modulus)
    object.__setattr__(self, "right_offset", self.right_offset % self.modulus)

  @property
  def n(self) -> int:
    return len(self.left_basis) + len(self.right_basis)

  def residues(self, original: Sequence[int | bool]) -> tuple[int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    split = len(self.left_basis)
    return (
      (self.left_offset
       + _subset_sum(original[:split], self.left_basis)) % self.modulus,
      (self.right_offset
       + _subset_sum(original[split:], self.right_basis)) % self.modulus,
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    left, right = self.residues(original)
    return left * right % self.modulus == self.target

  def semantic_groups(self) -> Mapping[
      tuple[int, int], tuple[tuple[int, ...], ...]
  ]:
    """Return raw representatives grouped by unit-product semantics.

    Affine dyadic charts intentionally cover the unit coset rather than every
    residue, so coverage is checked against exactly the semantic pairs needed
    by a unit target.
    """
    if math.gcd(self.target, self.modulus) != 1:
      raise ValueError("affine semantic groups currently require a unit target")

    def representatives(offset, basis):
      result = {residue: [] for residue in range(self.modulus)}
      for bits in itertools.product((0, 1), repeat=len(basis)):
        residue = (offset + _subset_sum(bits, basis)) % self.modulus
        result[residue].append(bits)
      return result

    left = representatives(self.left_offset, self.left_basis)
    right = representatives(self.right_offset, self.right_basis)
    required = {
      (
        residue,
        self.target * pow(residue, -1, self.modulus) % self.modulus,
      )
      for residue in range(self.modulus)
      if math.gcd(residue, self.modulus) == 1
    }
    missing = [
      semantic for semantic in sorted(required)
      if not left[semantic[0]] or not right[semantic[1]]
    ]
    if missing:
      raise ValueError(f"affine radix misses unit semantics {missing}")
    return {
      semantic: tuple(
        left_bits + right_bits
        for left_bits in left[semantic[0]]
        for right_bits in right[semantic[1]]
      )
      for semantic in sorted(required)
    }


@dataclass(frozen=True)
class ModularFarkasCertificate:
  """Exact quadratic-moment contradiction for a proposed zero codebook."""

  lower_rows: tuple[
    tuple[tuple[int, ...], tuple[int, ...], Fraction], ...
  ]
  zero_rows: tuple[
    tuple[tuple[int, ...], tuple[int, ...], Fraction], ...
  ]
  contradiction: Fraction


@dataclass(frozen=True)
class ModularQuadraticTrade:
  """Equal-moment valid and invalid row multisets obstructing a QUBO."""

  zero_rows: tuple[tuple[int, ...], ...]
  invalid_rows: tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class ModularAuxiliaryParityCertificate:
  """GF(2) contradiction proving one auxiliary bit is insufficient.

  Each equation names valid semantic residue pairs whose selected witness
  colors must have odd parity to break an exact lifted quadratic trade.  The
  indexed contradiction equations XOR to ``0 = 1``.
  """

  equations: tuple[tuple[tuple[int, int], ...], ...]
  contradiction_equations: tuple[int, ...]
  trades: tuple[ModularQuadraticTrade, ...]


@dataclass(frozen=True)
class PrimeModularLinearSolution:
  """Exact solution of a linear system over a prime field.

  ``particular`` sets every free coordinate to zero.  Adding any linear
  combination of ``nullspace`` directions, modulo ``modulus``, gives every
  other solution.  Keeping the nullspace explicit is important for expanded
  radices: it shows exactly when an added Boolean coordinate supplies genuine
  radix freedom and when Gaussian elimination is forced to give it weight
  zero.
  """

  modulus: int
  particular: tuple[int, ...]
  nullspace: tuple[tuple[int, ...], ...]
  rank: int


@dataclass(frozen=True)
class CompositeModularLinearSolution:
  """One exact solution of a linear system over ``Z/modulus Z``.

  Composite modular arithmetic is not a field, so Gaussian elimination may
  not invert a nonzero pivot.  ``smith_diagonal`` records the integer Smith
  invariants used for the divisibility test.  The particular solution is
  sufficient for fixed-chart affine/radix feasibility and is independently
  verified before return.
  """

  modulus: int
  particular: tuple[int, ...]
  smith_diagonal: tuple[int, ...]
  rank: int


@dataclass(frozen=True)
class FullRankPowerTwoQuotient:
  """Reusable exact quotient by a full-mod-2-rank column module.

  For a tall matrix ``A`` over ``Z/(2**r)``, full column rank modulo two
  guarantees an odd-determinant square row minor.  Values on those pivot rows
  determine the unique coefficient vector.  Subtracting that reconstruction
  on every other row gives an additive canonical syndrome for

      (Z/(2**r))**rows / image(A).

  Consequently ``syndrome(v) == 0`` is exactly equivalent to ``v`` lying in
  the column module, and the common 2-adic valuation of the syndrome is the
  exact number of low bits already representable.  This is substantially
  cheaper than resolving the same fixed matrix for every candidate column.
  """

  modulus: int
  matrix: tuple[tuple[int, ...], ...]
  pivot_rows: tuple[int, ...]
  free_rows: tuple[int, ...]
  inverse_pivot_matrix: tuple[tuple[int, ...], ...]

  def coefficients(self, values: Sequence[int]) -> tuple[int, ...]:
    """Return the unique coefficients matching ``values`` on pivot rows."""
    if len(values) != len(self.matrix):
      raise ValueError("value and quotient row counts differ")
    pivot_values = tuple(int(values[row]) % self.modulus
                         for row in self.pivot_rows)
    return tuple(
      sum(entry * value for entry, value in zip(row, pivot_values))
      % self.modulus
      for row in self.inverse_pivot_matrix
    )

  def syndrome(self, values: Sequence[int]) -> tuple[int, ...]:
    """Return the exact additive quotient signature of one value vector."""
    weights = self.coefficients(values)
    return tuple(
      (
        int(values[row])
        - sum(coefficient * weight
              for coefficient, weight in zip(self.matrix[row], weights))
      ) % self.modulus
      for row in self.free_rows
    )

  def contains(self, values: Sequence[int]) -> bool:
    """Whether ``values`` belongs to the compiled column module exactly."""
    return not any(self.syndrome(values))

  def represented_bits(self, values: Sequence[int]) -> int:
    """Largest ``b`` for which ``values`` is represented modulo ``2**b``."""
    syndrome = self.syndrome(values)
    exponent = self.modulus.bit_length() - 1
    if not any(syndrome):
      return exponent
    return min(
      (value & -value).bit_length() - 1
      for value in syndrome if value
    )


@dataclass(frozen=True)
class PrimeRadixLiftAnalysis:
  """Gaussian criterion for turning witness bits into radix coordinates.

  ``lift_forced_zero[j]`` is true precisely when every radix solution assigns
  weight zero to lift coordinate ``j``.  A false entry means that the witness
  coordinate can carry a nonzero modular radix weight; this is the substantive
  form of auxiliary absorption rather than merely renaming a zero-weight bit.
  """

  solution: PrimeModularLinearSolution
  base_width: int
  lift_width: int
  lift_forced_zero: tuple[bool, ...]


@dataclass(frozen=True)
class PrimeExponentProductEncoding:
  """Zero-auxiliary target-one-style encoding in multiplicative coordinates.

  The left Boolean word represents ``g**E`` and the right word represents
  ``g**(target_log-E)``.  Both words use the same bounded integer encoding of
  ``E``.  Consequently equality of their encoded exponents is exactly the
  fixed modular product relation.

  This is a complete direct modular QUBO, but its residue decoder is nonlinear.
  It is therefore not a drop-in replacement for CRT code that requires each
  operand residue to be an affine subset sum of its QUBO bits.
  """

  modulus: int
  target: int
  primitive_root: int
  target_log: int
  exponent_basis: tuple[int, ...]
  qubo: ModularQuboEncoding

  @property
  def width(self) -> int:
    return len(self.exponent_basis)

  def exponent(self, bits: Sequence[int | bool]) -> int:
    if len(bits) != self.width:
      raise ValueError(f"expected {self.width} exponent bits")
    if any(int(bit) not in (0, 1) for bit in bits):
      raise ValueError("exponent bits must be Boolean")
    return sum(
      int(bit) * weight
      for bit, weight in zip(bits, self.exponent_basis)
    )

  def left_residue(self, bits: Sequence[int | bool]) -> int:
    return pow(self.primitive_root, self.exponent(bits), self.modulus)

  def right_residue(self, bits: Sequence[int | bool]) -> int:
    exponent = (self.target_log - self.exponent(bits)) % (self.modulus - 1)
    return pow(self.primitive_root, exponent, self.modulus)

  def energy(
      self,
      left_bits: Sequence[int | bool],
      right_bits: Sequence[int | bool],
  ) -> int | float:
    bits = (
      tuple(int(bit) for bit in left_bits)
      + tuple(int(bit) for bit in right_bits)
    )
    if self.qubo.coefficients:
      return qubo_energy(self.qubo.coefficients, bits, ())
    return self.qubo.sparse_constant + sum(
      coefficient * bits[left] * bits[right]
      for left, right, coefficient in self.qubo.sparse_terms
    )

  def verify(self) -> tuple[bool, str]:
    """Verify the algebraic construction without a Cartesian truth table."""
    if not _is_prime(self.modulus) or self.modulus == 2:
      return False, "modulus must be an odd prime"
    if self.target % self.modulus == 0:
      return False, "target must be a unit"
    if pow(self.primitive_root, self.target_log, self.modulus) != self.target:
      return False, "target discrete logarithm is incorrect"
    represented = {
      sum(bit * weight for bit, weight in zip(bits, self.exponent_basis))
      for bits in itertools.product((0, 1), repeat=self.width)
    }
    if represented != set(range(self.modulus - 1)):
      return False, "exponent basis does not cover 0..modulus-2 exactly"
    if self.qubo.n != 2 * self.width or self.qubo.nsubs:
      return False, "QUBO dimensions do not match the exponent code"
    # Quadratic coefficients were compiled from (E_left-E_right)**2.  Checking
    # one word at a time avoids 2**(2w) verification while covering every
    # attainable exponent and the semantic decoder.
    representatives: dict[int, tuple[int, ...]] = {}
    for bits in itertools.product((0, 1), repeat=self.width):
      representatives.setdefault(self.exponent(bits), bits)
    for exponent, bits in representatives.items():
      if self.energy(bits, bits) != 0:
        return False, f"equal exponent {exponent} has nonzero energy"
      if self.left_residue(bits) * self.right_residue(bits) % self.modulus != (
          self.target % self.modulus
      ):
        return False, f"equal exponent {exponent} decodes incorrectly"
    return True, "verified"


@dataclass(frozen=True)
class PowerTwoExponentProductEncoding:
  """Linear-size fixed product QUBO in 2-adic unit-group coordinates.

  For ``r >= 3`` every odd residue modulo ``2**r`` has a unique form

  ``(-1)**sign * 5**exponent``,

  where ``sign`` is one bit and ``exponent`` has ``r - 2`` bits.  The right
  decoder maps the same coordinate word to ``target / left``.  The fixed
  product relation is therefore just bitwise equality between the two words.

  This gives ``2*r - 2`` variables, no auxiliaries, and QUBO coefficients in
  ``{-2, 0, 1}``.  As with :class:`PrimeExponentProductEncoding`, the decoder
  is nonlinear: these are multiplicative-log coordinates, not an affine
  subset-sum radix suitable for the current binary-to-CRT residue adapter.
  """

  exponent: int
  target: int
  qubo: ModularQuboEncoding

  @property
  def modulus(self) -> int:
    return 1 << self.exponent

  @property
  def width(self) -> int:
    return self.exponent - 1

  def _coordinate(
      self, bits: Sequence[int | bool]
  ) -> tuple[int, int]:
    if len(bits) != self.width:
      raise ValueError(f"expected {self.width} unit-coordinate bits")
    normalized = tuple(int(bit) for bit in bits)
    if any(bit not in (0, 1) for bit in normalized):
      raise ValueError("unit-coordinate bits must be Boolean")
    sign = normalized[0]
    exponent = sum(
      bit << index for index, bit in enumerate(normalized[1:])
    )
    return sign, exponent

  def left_residue(self, bits: Sequence[int | bool]) -> int:
    sign, exponent = self._coordinate(bits)
    value = pow(5, exponent, self.modulus)
    return (-value if sign else value) % self.modulus

  def right_residue(self, bits: Sequence[int | bool]) -> int:
    sign, exponent = self._coordinate(bits)
    value = pow(5, -exponent, self.modulus)
    if sign:
      value = -value
    return self.target * value % self.modulus

  def energy(
      self,
      left_bits: Sequence[int | bool],
      right_bits: Sequence[int | bool],
  ) -> int | float:
    bits = (
      tuple(int(bit) for bit in left_bits)
      + tuple(int(bit) for bit in right_bits)
    )
    if self.qubo.coefficients:
      return qubo_energy(self.qubo.coefficients, bits, ())
    return self.qubo.sparse_constant + sum(
      coefficient * bits[left] * bits[right]
      for left, right, coefficient in self.qubo.sparse_terms
    )

  def verify(self) -> tuple[bool, str]:
    """Verify dimensions, group order, decoder, and equality penalties."""
    if self.exponent < 2:
      return False, "exponent must be at least two"
    if self.target % 2 == 0:
      return False, "target must be odd"
    if self.qubo.n != 2 * self.width or self.qubo.nsubs:
      return False, "QUBO dimensions do not match the unit coordinates"
    magnitudes = (
      tuple(map(abs, self.qubo.coefficients))
      if self.qubo.coefficients
      else tuple(abs(term[2]) for term in self.qubo.sparse_terms)
    )
    if max(magnitudes, default=0) > 2:
      return False, "unit-coordinate QUBO coefficient exceeds two"
    if self.exponent >= 3:
      order = 1 << (self.exponent - 2)
      if pow(5, order, self.modulus) != 1:
        return False, "five does not have the claimed order"
      if order > 1 and pow(5, order // 2, self.modulus) == 1:
        return False, "five does not generate the 1 mod 4 subgroup"
    zero = (0,) * self.width
    if self.energy(zero, zero) != 0:
      return False, "equal unit coordinates have nonzero energy"
    if self.qubo.sparse_terms:
      expected_terms = {
        *((bit, bit, 1) for bit in range(2 * self.width)),
        *((bit, self.width + bit, -2)
          for bit in range(self.width)),
      }
      if set(self.qubo.sparse_terms) != expected_terms:
        return False, "sparse equality-penalty terms are incomplete"
    else:
      for bit in range(self.width):
        changed = tuple(
          int(index == bit) for index in range(self.width)
        )
        if self.energy(zero, changed) != 1:
          return False, "coordinate mismatch is not an equality penalty"
    probes = 1 << min(self.width, 8)
    for word in range(probes):
      bits = tuple(
        (word >> bit) & 1 for bit in range(self.width)
      )
      if (
          self.left_residue(bits) * self.right_residue(bits)
          % self.modulus
          != self.target % self.modulus
      ):
        return False, f"coordinate word {word} decodes incorrectly"
    return True, "verified"


@dataclass(frozen=True)
class AffineInverseCodebook:
  """A solver-free joint codebook for a prime target-one relation.

  A free Boolean word ``x`` represents

      left_offset + sum(left_directions[i] * x[i])

  on the left.  ``permutation[x]`` names a right Boolean word whose affine
  residue is its multiplicative inverse.  Thus the complete Boolean cube is
  paired without choosing residue representatives independently.

  This object proves a compact *codebook* construction.  It deliberately does
  not claim that the permutation graph is already the zero set of an ideal
  quadratic function.  Exposing that graph cheaply is the remaining QUBO
  problem.
  """

  modulus: int
  left_offset: int
  left_directions: tuple[int, ...]
  right_offset: int
  right_directions: tuple[int, ...]
  permutation: tuple[int, ...]

  @property
  def width(self) -> int:
    return len(self.left_directions)

  @property
  def size(self) -> int:
    return 1 << self.width

  @staticmethod
  def _bits(word: int, width: int) -> tuple[int, ...]:
    return tuple((word >> bit) & 1 for bit in range(width))

  def _value(
      self, offset: int, directions: Sequence[int], word: int
  ) -> int:
    if word < 0 or word >= self.size:
      raise ValueError(f"word must be in 0..{self.size - 1}")
    return (
      offset
      + sum(
        ((word >> bit) & 1) * weight
        for bit, weight in enumerate(directions)
      )
    ) % self.modulus

  def left_residue(self, word: int) -> int:
    return self._value(self.left_offset, self.left_directions, word)

  def right_residue(self, word: int) -> int:
    return self._value(self.right_offset, self.right_directions, word)

  def valid_rows(self) -> tuple[tuple[int, ...], ...]:
    """Return every paired free-word row, left bits followed by right bits."""
    return tuple(
      self._bits(left, self.width)
      + self._bits(right, self.width)
      for left, right in enumerate(self.permutation)
    )

  def lifted_problem(self) -> "ExistentialModularMultiplicationProblem":
    """Embed affine offsets as coordinates constrained to one in witnesses.

    This adapter lets the existing trade and coefficient tools inspect the
    construction.  The leading coordinate on each operand is fixed to one in
    :meth:`lifted_semantic_codebook`; a future affine-offset-aware QUBO API can
    omit those two literal coordinates.
    """
    return ExistentialModularMultiplicationProblem(
      self.modulus,
      1,
      (self.left_offset % self.modulus, *self.left_directions),
      (self.right_offset % self.modulus, *self.right_directions),
    )

  def lifted_semantic_codebook(
      self,
  ) -> Mapping[tuple[int, int], tuple[int, ...]]:
    """Choose one paired fixed-one witness for every nonzero residue."""
    codebook: dict[tuple[int, int], tuple[int, ...]] = {}
    for left_word, right_word in enumerate(self.permutation):
      left_residue = self.left_residue(left_word)
      right_residue = self.right_residue(right_word)
      semantic = (left_residue, right_residue)
      codebook.setdefault(
        semantic,
        (1, *self._bits(left_word, self.width),
         1, *self._bits(right_word, self.width)),
      )
    return codebook

  def lifted_candidate_groups(
      self,
  ) -> Mapping[tuple[int, int], tuple[tuple[int, ...], ...]]:
    """Return every fixed-one affine representative of each inverse pair.

    Unlike :meth:`lifted_semantic_codebook`, this does not commit to one word
    permutation.  It is the compact structured search space obtained by
    choosing the left and right representatives inside their matching affine
    residue fibers.
    """
    left: dict[int, list[tuple[int, ...]]] = {}
    right: dict[int, list[tuple[int, ...]]] = {}
    for word in range(self.size):
      left.setdefault(self.left_residue(word), []).append(
        (1, *self._bits(word, self.width))
      )
      right.setdefault(self.right_residue(word), []).append(
        (1, *self._bits(word, self.width))
      )
    return {
      (residue, inverse): tuple(
        left_word + right_word
        for left_word in left[residue]
        for right_word in right[inverse]
      )
      for residue in range(1, self.modulus)
      for inverse in (pow(residue, -1, self.modulus),)
    }

  def verify(self) -> tuple[bool, str]:
    """Exhaustively verify coverage, bijectivity, and target-one products."""
    if not _is_prime(self.modulus):
      return False, "modulus is not prime"
    if self.modulus == 2:
      return False, "affine inverse cubes currently require an odd prime"
    if len(self.right_directions) != self.width:
      return False, "left and right direction widths differ"
    if len(self.permutation) != self.size:
      return False, "permutation length does not equal the Boolean cube size"
    if set(self.permutation) != set(range(self.size)):
      return False, "right-word map is not a permutation"
    left_values = tuple(self.left_residue(word) for word in range(self.size))
    right_values = tuple(
      self.right_residue(word) for word in range(self.size)
    )
    if 0 in left_values or 0 in right_values:
      return False, "an affine cube contains residue zero"
    nonzero = set(range(1, self.modulus))
    if set(left_values) != nonzero:
      return False, "left affine cube does not cover every nonzero residue"
    if set(right_values) != nonzero:
      return False, "right affine cube does not cover every nonzero residue"
    for left_word, right_word in enumerate(self.permutation):
      if (
          self.left_residue(left_word)
          * self.right_residue(right_word)
      ) % self.modulus != 1:
        return False, f"word {left_word} is not paired with its inverse"
    if len(self.lifted_semantic_codebook()) != self.modulus - 1:
      return False, "semantic codebook does not contain every inverse pair"
    return True, "verified"


@dataclass(frozen=True)
class AffineInversePermutationOptimization:
  """Exact ANF optimization over binary duplicate-fiber pairings."""

  codebook: AffineInverseCodebook
  binary_fibers: int
  tested_permutations: int
  best_choice: int
  max_anf_degree: int
  unique_nonlinear_monomials: int
  total_anf_terms: int
  anf_supports: tuple[tuple[int, ...], ...]


def _is_prime(value: int) -> bool:
  if value < 2:
    return False
  if value % 2 == 0:
    return value == 2
  divisor = 3
  while divisor * divisor <= value:
    if value % divisor == 0:
      return False
    divisor += 2
  return True


def gap_free_subset_sum_bases(
    total: int,
    width: int,
    minimum: int = 1,
    prefix: tuple[int, ...] = (),
) -> Iterable[tuple[int, ...]]:
  """Yield sorted positive bases covering every integer from zero to total.

  A sorted positive basis is gap-free exactly when its first weight is one
  and each later weight is at most one plus the sum of its predecessors.
  Restricting the sum to ``total`` makes the subset sums cover the whole
  interval ``0..total``.  The enumeration is purely combinatorial.
  """
  if total < 0:
    raise ValueError("total must be nonnegative")
  if width < 0:
    raise ValueError("width must be nonnegative")
  if width == 0:
    if total == 0:
      yield prefix
    return
  prefix_sum = sum(prefix)
  for weight in range(minimum, total // width + 1):
    if weight > prefix_sum + 1:
      break
    yield from gap_free_subset_sum_bases(
      total - weight,
      width - 1,
      weight,
      prefix + (weight,),
    )


def lift_complete_integer_basis(
  basis: Sequence[int], target_total: int,
) -> tuple[int, ...]:
  """Lift a complete additive codebook into its next doubling band.

  If ``basis`` has total ``p`` and covers every integer in ``0..p``, then
  appending ``target_total-p`` covers ``0..target_total`` whenever
  ``p < target_total <= 2*p+1``.  The two represented intervals are
  ``[0,p]`` and ``[target_total-p,target_total]`` and therefore overlap or
  touch.  Applying this once to each operand costs exactly two residue
  coordinates for an entire modular leaf.
  """
  basis = tuple(map(int, basis))
  if any(weight <= 0 for weight in basis):
    raise ValueError("basis weights must be positive")
  source_total = sum(basis)
  delta = int(target_total) - source_total
  if delta <= 0:
    raise ValueError("target total must exceed the source total")
  if delta > source_total + 1:
    raise ValueError("target lies outside the source doubling band")
  running = 0
  for weight in sorted(basis):
    if weight > running + 1:
      raise ValueError("source basis does not cover its integer interval")
    running += weight
  return basis + (delta,)


def nearest_gap_free_subset_sum_bases(
    total: int,
    width: int,
    source_basis: Sequence[int],
    *,
    source_scale: int,
    target_scale: int,
    limit: int,
) -> tuple[tuple[int, ...], ...]:
  """Return the exact nearest complete bases without enumerating all of them.

  Distance is

  ``sum(abs(source_scale * weight - target_scale * source_weight))``.

  The best-first search uses an exact convex-allocation lower bound after
  relaxing sortedness and the gap-free upper bounds.  Consequently completed
  bases leave the queue in nondecreasing distance order.  This is intended
  for transferring a small catalog neighborhood to a larger modulus, where
  exhaustive partition enumeration is the wrong scaling regime.
  """
  source_basis = tuple(map(int, source_basis))
  if total < 0 or width < 0:
    raise ValueError("total and width must be nonnegative")
  if len(source_basis) != width:
    raise ValueError("source basis width does not match")
  if source_scale < 1 or target_scale < 1:
    raise ValueError("distance scales must be positive")
  if limit < 0:
    raise ValueError("limit must be nonnegative")
  if limit == 0:
    return ()

  relaxed_cache: dict[tuple[int, int, int], int | None] = {}

  def relaxed_cost(index: int, slots: int, residue: int, minimum: int):
    key = (index, residue, minimum)
    if key in relaxed_cache:
      return relaxed_cache[key]
    if slots == 0:
      result = 0 if residue == 0 else None
      relaxed_cache[key] = result
      return result
    extra = residue - slots * minimum
    if extra < 0:
      relaxed_cache[key] = None
      return None
    values = [minimum] * slots
    costs = [
      abs(source_scale * minimum - target_scale * source_basis[index + j])
      for j in range(slots)
    ]
    increments = []
    for offset in range(slots):
      current = values[offset]
      next_cost = abs(
        source_scale * (current + 1)
        - target_scale * source_basis[index + offset]
      )
      heapq.heappush(increments, (next_cost - costs[offset], offset))
    result = sum(costs)
    for _unused in range(extra):
      marginal, offset = heapq.heappop(increments)
      result += marginal
      values[offset] += 1
      current_cost = abs(
        source_scale * values[offset]
        - target_scale * source_basis[index + offset]
      )
      next_cost = abs(
        source_scale * (values[offset] + 1)
        - target_scale * source_basis[index + offset]
      )
      heapq.heappush(
        increments, (next_cost - current_cost, offset)
      )
    relaxed_cache[key] = result
    return result

  initial_bound = relaxed_cost(0, width, total, 1)
  if initial_bound is None:
    return ()
  # bound, prefix, remaining total, prefix sum, accumulated exact cost
  queue = [(initial_bound, (), total, 0, 0)]
  result = []
  while queue and len(result) < limit:
    _bound, prefix, remaining, prefix_sum, accumulated = heapq.heappop(queue)
    slots = width - len(prefix)
    if slots == 0:
      if remaining == 0:
        result.append(prefix)
      continue
    minimum = prefix[-1] if prefix else 1
    maximum = min(remaining // slots, prefix_sum + 1)
    for weight in range(minimum, maximum + 1):
      new_remaining = remaining - weight
      future = slots - 1
      new_sum = prefix_sum + weight
      if future and new_remaining > (new_sum + 1) * ((1 << future) - 1):
        continue
      tail_bound = relaxed_cost(
        len(prefix) + 1, future, new_remaining, weight
      )
      if tail_bound is None:
        continue
      new_accumulated = accumulated + abs(
        source_scale * weight
        - target_scale * source_basis[len(prefix)]
      )
      heapq.heappush(queue, (
        new_accumulated + tail_bound,
        prefix + (weight,),
        new_remaining,
        new_sum,
        new_accumulated,
      ))
  return tuple(result)


def _affine_cube_values(
    modulus: int, offset: int, directions: Sequence[int]
) -> tuple[int, ...]:
  values = [offset % modulus]
  for direction in directions:
    values += [
      (value + int(direction)) % modulus for value in values
    ]
  return tuple(values)


def _inverse_cube_permutation(
    modulus: int,
    left_values: Sequence[int],
    right_values: Sequence[int],
) -> tuple[int, ...] | None:
  if 0 in left_values or 0 in right_values:
    return None
  right_by_residue: dict[int, list[int]] = {}
  for word, residue in enumerate(right_values):
    right_by_residue.setdefault(int(residue), []).append(word)
  permutation: list[int] = []
  for residue in left_values:
    inverse = pow(int(residue), -1, modulus)
    candidates = right_by_residue.get(inverse)
    if not candidates:
      return None
    permutation.append(candidates.pop(0))
  if any(candidates for candidates in right_by_residue.values()):
    return None
  return tuple(permutation)


def _deconvolve_affine_direction(
    counts: Sequence[int], direction: int, modulus: int
) -> tuple[int, ...] | None:
  """Exactly remove ``delta_0 + delta_direction`` from a cyclic histogram.

  For odd ``modulus``, ``H[r] = G[r] + G[r-direction]`` has the unique
  solution

      2 G[r] = sum((-1)**j H[r-j*direction], j=0..modulus-1).

  Returning only nonnegative integral solutions turns affine-cube
  factorization into exact combinatorial backtracking rather than numerical
  polynomial factorization.
  """
  result: list[int] = []
  for residue in range(modulus):
    doubled = sum(
      (1 if step % 2 == 0 else -1)
      * int(counts[(residue - step * direction) % modulus])
      for step in range(modulus)
    )
    if doubled < 0 or doubled % 2:
      return None
    result.append(doubled // 2)
  return tuple(result)


def factor_affine_cube_histogram(
    modulus: int,
    counts: Sequence[int],
    width: int,
) -> tuple[int, tuple[int, ...]] | None:
  """Factor a cyclic multiset as one affine Boolean subset-sum cube.

  A returned ``(offset, directions)`` satisfies

      counts[r] = # {x: offset + sum(directions[i]*x[i]) == r mod p}.

  Directions are canonicalized to ``1..(p-1)//2``: replacing ``-d`` by
  ``d`` merely shifts the cube offset.  The routine is exhaustive and exact
  for the requested width.  Its backtracking is strongly pruned by integral
  nonnegativity, but no polynomial worst-case bound is claimed.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  if width < 0:
    raise ValueError("width must be nonnegative")
  normalized = tuple(int(value) for value in counts)
  if len(normalized) != modulus:
    raise ValueError("histogram length must equal the modulus")
  if any(value < 0 for value in normalized):
    raise ValueError("histogram counts must be nonnegative")
  if sum(normalized) != 1 << width:
    raise ValueError("histogram mass must equal 2**width")

  failed: set[tuple[tuple[int, ...], int, int]] = set()

  def recurse(
      histogram: tuple[int, ...],
      remaining: int,
      minimum_direction: int,
  ) -> tuple[int, tuple[int, ...]] | None:
    if remaining == 0:
      support = tuple(
        residue for residue, count in enumerate(histogram) if count
      )
      if len(support) == 1 and histogram[support[0]] == 1:
        return support[0], ()
      return None
    key = (histogram, remaining, minimum_direction)
    if key in failed:
      return None
    for direction in range(
        minimum_direction, (modulus - 1) // 2 + 1
    ):
      quotient = _deconvolve_affine_direction(
        histogram, direction, modulus
      )
      if quotient is None:
        continue
      factored = recurse(quotient, remaining - 1, direction)
      if factored is not None:
        offset, directions = factored
        return offset, (direction, *directions)
    failed.add(key)
    return None

  result = recurse(normalized, width, 1)
  if result is None:
    return None
  offset, directions = result
  reconstructed = [0] * modulus
  for residue in _affine_cube_values(modulus, offset, directions):
    reconstructed[residue] += 1
  if tuple(reconstructed) != normalized:
    raise AssertionError("invalid affine-cube histogram factorization")
  return result


def find_factored_affine_inverse_codebook(
    modulus: int,
    free_width: int | None = None,
) -> AffineInverseCodebook | None:
  """Find a bounded-left/arbitrary-right affine inverse codebook exactly.

  Every gap-free left cube ``1 + subset_sum(basis)`` is enumerated.  Its
  inverse-residue histogram is then factored with
  :func:`factor_affine_cube_histogram`, covering *all* right affine cubes of
  the same width rather than an enumerated list of right bases.

  ``None`` excludes this complete bounded-left affine family only.  It does
  not exclude non-affine codebooks or modular left cubes unrelated to an
  interval-covering basis.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  if free_width is None:
    free_width = math.ceil(math.log2(modulus - 1))
  if free_width < 1 or (1 << free_width) < modulus - 1:
    raise ValueError("free_width is too small to cover the nonzero residues")

  for left_directions in gap_free_subset_sum_bases(
      modulus - 2, free_width
  ):
    left_values = _affine_cube_values(modulus, 1, left_directions)
    inverse_counts = [0] * modulus
    for value in left_values:
      inverse_counts[pow(value, -1, modulus)] += 1
    right_factorization = factor_affine_cube_histogram(
      modulus, inverse_counts, free_width
    )
    if right_factorization is None:
      continue
    right_offset, right_directions = right_factorization
    right_values = _affine_cube_values(
      modulus, right_offset, right_directions
    )
    permutation = _inverse_cube_permutation(
      modulus, left_values, right_values
    )
    if permutation is None:
      raise AssertionError("factored inverse histogram did not admit a pairing")
    result = AffineInverseCodebook(
      modulus,
      1,
      tuple(left_directions),
      right_offset,
      tuple(right_directions),
      permutation,
    )
    verified, message = result.verify()
    if not verified:
      raise AssertionError(message)
    return result
  return None


def find_scaled_affine_inverse_codebook(
    modulus: int,
    free_width: int | None = None,
) -> AffineInverseCodebook | None:
  """Find a joint inverse codebook by scaled affine-cube enumeration.

  The left cube is ``1 + subset_sum(basis)`` with a gap-free basis summing to
  ``modulus - 2``.  It therefore covers every nonzero residue.  For every
  unit ``u`` this routine tests whether the multiset inverse of that cube is
  exactly its scalar multiple ``u * cube``.  A match supplies both radices and
  a complete word permutation without SAT, MILP, or floating point.

  ``None`` is exhaustive only for this scaled-self-cube family, not for all
  possible joint codebooks.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  if free_width is None:
    free_width = math.ceil(math.log2(modulus - 1))
  if free_width < 1 or (1 << free_width) < modulus - 1:
    raise ValueError("free_width is too small to cover the nonzero residues")

  for directions in gap_free_subset_sum_bases(
      modulus - 2, free_width
  ):
    left_values = _affine_cube_values(modulus, 1, directions)
    inverse_multiset = sorted(
      pow(value, -1, modulus) for value in left_values
    )
    for unit in range(1, modulus):
      right_values = tuple(
        unit * value % modulus for value in left_values
      )
      if sorted(right_values) != inverse_multiset:
        continue
      right_directions = tuple(
        unit * direction % modulus for direction in directions
      )
      permutation = _inverse_cube_permutation(
        modulus, left_values, right_values
      )
      if permutation is None:
        raise AssertionError("equal inverse multisets did not admit a pairing")
      result = AffineInverseCodebook(
        modulus,
        1,
        tuple(directions),
        unit,
        right_directions,
        permutation,
      )
      verified, message = result.verify()
      if not verified:
        raise AssertionError(message)
      return result
  return None


def find_paired_affine_inverse_codebook(
    modulus: int,
    free_width: int | None = None,
) -> AffineInverseCodebook | None:
  """Search paired bounded affine cubes with arbitrary right offset.

  This strictly contains :func:`find_scaled_affine_inverse_codebook`.  Both
  direction tuples are unit-scaled gap-free bases of sum ``modulus - 2``;
  the right offset is independent.  Candidate right multisets are indexed
  once, so every left inverse histogram is a dictionary lookup rather than a
  representative-selection search.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  if free_width is None:
    free_width = math.ceil(math.log2(modulus - 1))
  if free_width < 1 or (1 << free_width) < modulus - 1:
    raise ValueError("free_width is too small to cover the nonzero residues")
  bases = tuple(gap_free_subset_sum_bases(modulus - 2, free_width))

  right_index: dict[
    tuple[int, ...], tuple[int, tuple[int, ...]]
  ] = {}
  for basis in bases:
    for unit in range(1, modulus):
      directions = tuple(unit * weight % modulus for weight in basis)
      for offset in range(1, modulus):
        values = _affine_cube_values(modulus, offset, directions)
        if 0 in values:
          continue
        right_index.setdefault(
          tuple(sorted(values)), (offset, directions)
        )

  for left_directions in bases:
    left_values = _affine_cube_values(modulus, 1, left_directions)
    key = tuple(sorted(
      pow(value, -1, modulus) for value in left_values
    ))
    right_parameters = right_index.get(key)
    if right_parameters is None:
      continue
    right_offset, right_directions = right_parameters
    right_values = _affine_cube_values(
      modulus, right_offset, right_directions
    )
    permutation = _inverse_cube_permutation(
      modulus, left_values, right_values
    )
    if permutation is None:
      raise AssertionError("indexed inverse multisets did not admit a pairing")
    result = AffineInverseCodebook(
      modulus,
      1,
      tuple(left_directions),
      right_offset,
      tuple(right_directions),
      permutation,
    )
    verified, message = result.verify()
    if not verified:
      raise AssertionError(message)
    return result
  return None


def _truth_table_anf_bits(truth: int, width: int) -> int:
  """Return the packed algebraic-normal-form coefficients of a truth table."""
  size = 1 << width
  result = int(truth)
  for bit in range(width):
    step = 1 << bit
    for mask in range(size):
      if mask & step and (result >> (mask ^ step)) & 1:
        result ^= 1 << mask
  return result


def optimize_affine_inverse_permutation_anf(
    codebook: AffineInverseCodebook,
    *,
    maximum_binary_fibers: int = 24,
) -> AffineInversePermutationOptimization:
  """Exhaust every inverse pairing when duplicate fibers have size at most 2.

  A residue represented twice on each side contributes one independent swap.
  Gray-code enumeration updates the packed ANFs by XOR, so all ``2**f``
  pairings are tested without SAT.  The lexicographic objective is

  ``(maximum ANF degree, unique nonlinear monomials, total ANF terms)``.

  This is a codebook-complexity metric, not yet a QUBO-size theorem: XOR/AND
  circuit factoring can use fewer gates than a literal ANF expansion.
  """
  verified, message = codebook.verify()
  if not verified:
    raise ValueError(f"invalid affine inverse codebook: {message}")
  width = codebook.width
  size = codebook.size
  left_by_residue: dict[int, list[int]] = {}
  right_by_residue: dict[int, list[int]] = {}
  for word in range(size):
    left_by_residue.setdefault(codebook.left_residue(word), []).append(word)
    right_by_residue.setdefault(codebook.right_residue(word), []).append(word)

  fibers: list[tuple[tuple[int, int], tuple[int, int]]] = []
  for residue, left_words in sorted(left_by_residue.items()):
    right_words = right_by_residue[pow(residue, -1, codebook.modulus)]
    if len(left_words) != len(right_words):
      raise AssertionError("inverse residue multiplicities differ")
    if len(left_words) == 1:
      continue
    if len(left_words) != 2:
      raise ValueError(
        "ANF optimizer currently requires duplicate multiplicities at most two"
      )
    fibers.append((
      (left_words[0], left_words[1]),
      (right_words[0], right_words[1]),
    ))
  if len(fibers) > maximum_binary_fibers:
    raise ValueError(
      f"{len(fibers)} binary fibers exceed limit {maximum_binary_fibers}"
    )

  truth_tables = tuple(
    sum(
      ((right_word >> output) & 1) << left_word
      for left_word, right_word in enumerate(codebook.permutation)
    )
    for output in range(width)
  )
  anfs = [
    _truth_table_anf_bits(truth, width) for truth in truth_tables
  ]
  degree_masks = tuple(
    sum(
      1 << monomial
      for monomial in range(size)
      if monomial.bit_count() == degree
    )
    for degree in range(width + 1)
  )
  nonlinear_mask = sum(degree_masks[2:])

  deltas: list[tuple[int, ...]] = []
  for left_words, right_words in fibers:
    changed_outputs = right_words[0] ^ right_words[1]
    truth_delta = (1 << left_words[0]) | (1 << left_words[1])
    anf_delta = _truth_table_anf_bits(truth_delta, width)
    deltas.append(tuple(
      anf_delta if (changed_outputs >> output) & 1 else 0
      for output in range(width)
    ))

  def score(values: Sequence[int]) -> tuple[int, int, int]:
    union = 0
    for value in values:
      union |= value
    maximum_degree = next(
      degree
      for degree in range(width, -1, -1)
      if union & degree_masks[degree]
    )
    return (
      maximum_degree,
      (union & nonlinear_mask).bit_count(),
      sum(value.bit_count() for value in values),
    )

  best_score = score(anfs)
  best_choice = 0
  best_anfs = tuple(anfs)
  previous_gray = 0
  for iteration in range(1, 1 << len(fibers)):
    gray = iteration ^ (iteration >> 1)
    changed = (gray ^ previous_gray).bit_length() - 1
    for output, delta in enumerate(deltas[changed]):
      anfs[output] ^= delta
    candidate_score = score(anfs)
    if candidate_score < best_score:
      best_score = candidate_score
      best_choice = gray
      best_anfs = tuple(anfs)
    previous_gray = gray

  permutation = list(codebook.permutation)
  for fiber, (left_words, _right_words) in enumerate(fibers):
    if (best_choice >> fiber) & 1:
      first, second = left_words
      permutation[first], permutation[second] = (
        permutation[second], permutation[first]
      )
  optimized = AffineInverseCodebook(
    codebook.modulus,
    codebook.left_offset,
    codebook.left_directions,
    codebook.right_offset,
    codebook.right_directions,
    tuple(permutation),
  )
  verified, message = optimized.verify()
  if not verified:
    raise AssertionError(message)
  anf_supports = tuple(
    tuple(
      monomial for monomial in range(size)
      if (anf >> monomial) & 1
    )
    for anf in best_anfs
  )
  return AffineInversePermutationOptimization(
    optimized,
    len(fibers),
    1 << len(fibers),
    best_choice,
    *best_score,
    anf_supports,
  )


def solve_prime_modular_linear_system(
    matrix: Sequence[Sequence[int]],
    right_hand_side: Sequence[int],
    modulus: int,
) -> PrimeModularLinearSolution | None:
  """Solve ``matrix * x = right_hand_side (mod modulus)`` exactly.

  This is ordinary reduced-row Gaussian elimination over ``GF(modulus)``.
  It is solver-free and polynomial in the matrix dimensions.  Composite
  moduli deliberately require a separate Smith-normal-form implementation;
  silently treating a nonunit pivot as invertible would be incorrect.

  ``None`` means that the equality system is inconsistent.  It says nothing
  about QUBO positivity, which is a system of inequalities rather than a
  modular linear system.
  """
  if not _is_prime(modulus):
    raise ValueError("modulus must be prime")
  if len(matrix) != len(right_hand_side):
    raise ValueError("matrix and right-hand side row counts differ")
  if not matrix:
    raise ValueError("matrix must contain at least one row")
  width = len(matrix[0])
  if not width or any(len(row) != width for row in matrix):
    raise ValueError("matrix rows must have one positive common width")

  reduced = [
    [*(int(value) % modulus for value in row),
     int(result) % modulus]
    for row, result in zip(matrix, right_hand_side)
  ]
  pivots: list[int] = []
  pivot_row = 0
  for column in range(width):
    selected = next(
      (row for row in range(pivot_row, len(reduced))
       if reduced[row][column]),
      None,
    )
    if selected is None:
      continue
    reduced[pivot_row], reduced[selected] = (
      reduced[selected], reduced[pivot_row]
    )
    inverse = pow(reduced[pivot_row][column], -1, modulus)
    reduced[pivot_row] = [
      value * inverse % modulus for value in reduced[pivot_row]
    ]
    for row in range(len(reduced)):
      if row == pivot_row or not reduced[row][column]:
        continue
      multiplier = reduced[row][column]
      reduced[row] = [
        (value - multiplier * pivot_value) % modulus
        for value, pivot_value in zip(
          reduced[row], reduced[pivot_row]
        )
      ]
    pivots.append(column)
    pivot_row += 1
    if pivot_row == len(reduced):
      break

  if any(
      not any(row[:width]) and row[width]
      for row in reduced
  ):
    return None

  particular = [0] * width
  for row, pivot in enumerate(pivots):
    particular[pivot] = reduced[row][width]
  free_columns = [
    column for column in range(width) if column not in pivots
  ]
  nullspace: list[tuple[int, ...]] = []
  for free in free_columns:
    direction = [0] * width
    direction[free] = 1
    for row, pivot in enumerate(pivots):
      direction[pivot] = -reduced[row][free] % modulus
    nullspace.append(tuple(direction))

  solution = PrimeModularLinearSolution(
    modulus,
    tuple(particular),
    tuple(nullspace),
    len(pivots),
  )
  if any(
      sum(value * weight for value, weight in zip(row, particular))
      % modulus != result % modulus
      for row, result in zip(matrix, right_hand_side)
  ):
    raise AssertionError("invalid modular Gaussian solution")
  if any(
      any(
        sum(value * weight for value, weight in zip(row, direction))
        % modulus
        for row in matrix
      )
      for direction in nullspace
  ):
    raise AssertionError("invalid modular Gaussian nullspace")
  return solution


def solve_composite_modular_linear_system(
    matrix: Sequence[Sequence[int]],
    right_hand_side: Sequence[int],
    modulus: int,
) -> CompositeModularLinearSolution | None:
  """Solve ``matrix * x = right_hand_side (mod modulus)`` by Smith form.

  ``None`` is an exact module-membership failure.  Unlike field Gaussian
  elimination, the Smith divisibility conditions remain valid for prime
  powers and arbitrary composite moduli.  This routine intentionally returns
  one particular solution rather than a full module presentation; fixed-chart
  technology mapping needs membership and witness weights first.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if len(matrix) != len(right_hand_side):
    raise ValueError("matrix and right-hand side row counts differ")
  if not matrix:
    raise ValueError("matrix must contain at least one row")
  width = len(matrix[0])
  if not width or any(len(row) != width for row in matrix):
    raise ValueError("matrix rows must have one positive common width")

  import sympy as sp
  from sympy import ZZ
  from sympy.polys.matrices import DomainMatrix
  from sympy.polys.matrices.normalforms import smith_normal_decomp

  integer_matrix = sp.Matrix([
    [int(value) for value in row] for row in matrix
  ])
  domain = DomainMatrix.from_Matrix(integer_matrix).convert_to(ZZ)
  smith_domain, left_domain, right_domain = smith_normal_decomp(domain)
  smith = smith_domain.to_Matrix()
  left = left_domain.to_Matrix()
  right = right_domain.to_Matrix()
  transformed_rhs = left * sp.Matrix([int(value) for value in right_hand_side])
  diagonal_width = min(smith.rows, smith.cols)
  transformed_solution = [0] * width
  diagonal = []
  rank = 0
  for row in range(smith.rows):
    pivot = int(smith[row, row]) if row < diagonal_width else 0
    rhs = int(transformed_rhs[row])
    if not pivot:
      if rhs % modulus:
        return None
      continue
    rank += 1
    diagonal.append(pivot)
    divisor = math.gcd(abs(pivot), modulus)
    if rhs % divisor:
      return None
    reduced_modulus = modulus // divisor
    if reduced_modulus == 1:
      transformed_solution[row] = 0
    else:
      reduced_pivot = (pivot // divisor) % reduced_modulus
      reduced_rhs = (rhs // divisor) % reduced_modulus
      transformed_solution[row] = (
        reduced_rhs * pow(reduced_pivot, -1, reduced_modulus)
      ) % reduced_modulus

  particular_matrix = right * sp.Matrix(transformed_solution)
  particular = tuple(int(value) % modulus for value in particular_matrix)
  if any(
      sum(value * weight for value, weight in zip(row, particular)) % modulus
      != int(result) % modulus
      for row, result in zip(matrix, right_hand_side)
  ):
    raise AssertionError("invalid composite modular Smith solution")
  return CompositeModularLinearSolution(
    modulus,
    particular,
    tuple(diagonal),
    rank,
  )


def compile_full_rank_power_two_quotient(
    matrix: Sequence[Sequence[int]], modulus: int,
) -> FullRankPowerTwoQuotient:
  """Compile an exact reusable quotient for a fixed full-rank matrix.

  The matrix must have full column rank after reduction modulo two.  That is
  the common dyadic state-decoder case (constant, input bits, and independent
  exposed states).  General rank-deficient modules continue to use
  :func:`solve_power_of_two_modular_linear_system`.
  """
  if modulus < 2 or modulus & (modulus - 1):
    raise ValueError("modulus must be a power of two at least two")
  if not matrix:
    raise ValueError("matrix must contain at least one row")
  width = len(matrix[0])
  if not width or any(len(row) != width for row in matrix):
    raise ValueError("matrix rows must have one positive common width")
  if len(matrix) < width:
    raise ValueError("a full-column-rank matrix cannot have fewer rows")
  normalized = tuple(
    tuple(int(value) % modulus for value in row) for row in matrix
  )

  # Select a row basis over GF(2).  Provenance is unnecessary here: the
  # selected original rows themselves form the desired odd minor.
  basis: dict[int, int] = {}
  pivot_rows = []
  for row_index, row in enumerate(normalized):
    vector = sum((value & 1) << column
                 for column, value in enumerate(row))
    reduced = vector
    while reduced:
      pivot = reduced.bit_length() - 1
      existing = basis.get(pivot)
      if existing is None:
        basis[pivot] = reduced
        pivot_rows.append(row_index)
        break
      reduced ^= existing
    if len(pivot_rows) == width:
      break
  if len(pivot_rows) != width:
    raise ValueError("matrix is not full column rank modulo two")

  # Invert the odd-determinant pivot minor directly in Z/(2**r).  Every
  # elimination stage has an odd pivot because the remaining minor is still
  # nonsingular modulo two.
  augmented = [
    [*normalized[row], *(int(i == j) for j in range(width))]
    for i, row in enumerate(pivot_rows)
  ]
  for column in range(width):
    selected = next(
      (row for row in range(column, width)
       if augmented[row][column] & 1),
      None,
    )
    if selected is None:
      raise AssertionError("GF(2)-independent minor lost an odd pivot")
    augmented[column], augmented[selected] = (
      augmented[selected], augmented[column]
    )
    inverse = pow(augmented[column][column], -1, modulus)
    augmented[column] = [value * inverse % modulus
                         for value in augmented[column]]
    for row in range(width):
      if row == column:
        continue
      factor = augmented[row][column]
      if not factor:
        continue
      augmented[row] = [
        (value - factor * pivot_value) % modulus
        for value, pivot_value in zip(augmented[row], augmented[column])
      ]
  inverse_pivot_matrix = tuple(
    tuple(row[width:]) for row in augmented
  )
  pivot_set = set(pivot_rows)
  compiled = FullRankPowerTwoQuotient(
    modulus,
    normalized,
    tuple(pivot_rows),
    tuple(row for row in range(len(normalized)) if row not in pivot_set),
    inverse_pivot_matrix,
  )
  # A cheap construction invariant catches orientation mistakes immediately.
  for column in range(width):
    values = tuple(row[column] for row in normalized)
    syndrome = compiled.syndrome(values)
    if any(syndrome):
      raise AssertionError(
        "compiled quotient does not annihilate its matrix: "
        f"pivot_rows={pivot_rows}, inverse={inverse_pivot_matrix}, "
        f"column={column}, syndrome={syndrome}"
      )
  return compiled


def solve_power_of_two_modular_linear_system(
    matrix: Sequence[Sequence[int]],
    right_hand_side: Sequence[int],
    modulus: int,
) -> CompositeModularLinearSolution | None:
  """Fast exact linear solve over ``Z/2^k Z`` by unit elimination.

  Odd pivots are units and are eliminated exactly.  If a residual system has
  no odd coefficient, every left-hand side is even; an odd right-hand side is
  therefore inconsistent, while an even system can be divided by two and
  solved modulo half the modulus.  Repeating these two operations is a
  specialized Howell/Smith reduction with no branch-and-bound search.
  """
  if modulus < 2 or modulus & (modulus - 1):
    raise ValueError("modulus must be a power of two at least two")
  if len(matrix) != len(right_hand_side):
    raise ValueError("matrix and right-hand side row counts differ")
  if not matrix:
    raise ValueError("matrix must contain at least one row")
  width = len(matrix[0])
  if not width or any(len(row) != width for row in matrix):
    raise ValueError("matrix rows must have one positive common width")

  initial_matrix = tuple(tuple(int(value) for value in row) for row in matrix)
  initial_rhs = tuple(int(value) for value in right_hand_side)

  def reduce_system(rows, rhs, current_modulus, scale):
    variable_count = len(rows[0]) if rows else 0
    if current_modulus == 1:
      return [0] * variable_count, [], 0
    normalized_rows = [
      [value % current_modulus for value in row] for row in rows
    ]
    normalized_rhs = [value % current_modulus for value in rhs]
    kept_rows = []
    kept_rhs = []
    for row, target in zip(normalized_rows, normalized_rhs):
      if any(row):
        kept_rows.append(row)
        kept_rhs.append(target)
      elif target:
        return None
    if not kept_rows:
      return [0] * variable_count, [], 0

    pivot = next(
      (
        (row_index, column)
        for row_index, row in enumerate(kept_rows)
        for column, value in enumerate(row)
        if value & 1
      ),
      None,
    )
    if pivot is None:
      if any(target & 1 for target in kept_rhs):
        return None
      divided_rows = [
        [value // 2 for value in row] for row in kept_rows
      ]
      divided_rhs = [target // 2 for target in kept_rhs]
      return reduce_system(
        divided_rows, divided_rhs, current_modulus // 2, scale * 2
      )

    pivot_row_index, pivot_column = pivot
    pivot_row = kept_rows[pivot_row_index]
    pivot_rhs = kept_rhs[pivot_row_index]
    inverse = pow(pivot_row[pivot_column], -1, current_modulus)
    pivot_row = [value * inverse % current_modulus for value in pivot_row]
    pivot_rhs = pivot_rhs * inverse % current_modulus
    remaining_rows = []
    remaining_rhs = []
    for row_index, (row, target) in enumerate(zip(kept_rows, kept_rhs)):
      if row_index == pivot_row_index:
        continue
      factor = row[pivot_column]
      reduced_row = [
        (value - factor * pivot_value) % current_modulus
        for value, pivot_value in zip(row, pivot_row)
      ]
      reduced_target = (target - factor * pivot_rhs) % current_modulus
      remaining_rows.append(
        reduced_row[:pivot_column] + reduced_row[pivot_column + 1:]
      )
      remaining_rhs.append(reduced_target)
    if not remaining_rows:
      tail_solution, tail_diagonal, tail_rank = (
        [0] * (variable_count - 1), [], 0
      )
    else:
      reduced = reduce_system(
        remaining_rows, remaining_rhs, current_modulus, scale
      )
      if reduced is None:
        return None
      tail_solution, tail_diagonal, tail_rank = reduced
    pivot_value = (
      pivot_rhs
      - sum(
        coefficient * value
        for column, (coefficient, value) in enumerate(zip(
          pivot_row[:pivot_column] + pivot_row[pivot_column + 1:],
          tail_solution,
        ))
      )
    ) % current_modulus
    solution = list(tail_solution)
    solution.insert(pivot_column, pivot_value)
    return solution, [scale, *tail_diagonal], tail_rank + 1

  reduced = reduce_system(
    [list(row) for row in initial_matrix], list(initial_rhs), modulus, 1
  )
  if reduced is None:
    return None
  particular, diagonal, rank = reduced
  particular_tuple = tuple(value % modulus for value in particular)
  if any(
      sum(value * weight for value, weight in zip(row, particular_tuple)) % modulus
      != target % modulus
      for row, target in zip(initial_matrix, initial_rhs)
  ):
    raise AssertionError("invalid power-of-two modular solution")
  return CompositeModularLinearSolution(
    modulus,
    particular_tuple,
    tuple(diagonal),
    rank,
  )


def recover_prime_radix_weights(
    modulus: int,
    residue_codewords: Mapping[int, Sequence[int]],
) -> PrimeModularLinearSolution | None:
  """Recover all radix weights for a fixed Boolean residue codebook.

  ``residue_codewords[r]`` is the proposed Boolean word representing residue
  ``r``.  The weights satisfy ``codeword[r] * weights == r (mod modulus)``.
  Thus a coordinate-lift theorem immediately compiles to radix weights by
  Gaussian elimination.  The function intentionally does not choose the
  codewords or certify that a quadratic function is nonnegative away from
  them; those are the two non-linear parts of the compact QUBO problem.
  """
  if not residue_codewords:
    raise ValueError("residue codebook must not be empty")
  normalized = {
    int(residue) % modulus: tuple(int(bit) for bit in codeword)
    for residue, codeword in residue_codewords.items()
  }
  if len(normalized) != len(residue_codewords):
    raise ValueError("residue keys must be distinct modulo the modulus")
  if any(bit not in (0, 1)
         for codeword in normalized.values() for bit in codeword):
    raise ValueError("residue codewords must be Boolean")
  ordered = tuple(sorted(normalized))
  return solve_prime_modular_linear_system(
    tuple(normalized[residue] for residue in ordered),
    ordered,
    modulus,
  )


def analyze_prime_radix_lift(
    modulus: int,
    residue_codewords: Mapping[int, Sequence[int]],
    lift_labels: Mapping[int, Sequence[int]],
) -> PrimeRadixLiftAnalysis | None:
  """Test whether residue-indexed witnesses are genuine radix coordinates.

  For target one modulo a prime, each valid pair is ``(a, inverse(a))``.
  Consequently every auxiliary zero witness is automatically a function of
  either semantic residue and may be appended to that operand's codeword.
  Giving every appended coordinate weight zero always preserves the radix.

  The nontrivial question is whether an appended coordinate can receive a
  nonzero weight while all codewords still represent their residues.  This is
  exactly the nullspace question for

      [codeword(a), lift(a)] * weights = a (mod modulus).

  The returned forced-zero mask answers it with prime-field Gaussian
  elimination.  ``None`` means that the proposed combined codebook is
  inconsistent.  When the base codebook already represents the residues, a
  single lift column can carry nonzero weight exactly when it belongs to the
  modular column span of the base code matrix.  An independent new witness is
  therefore forced to weight zero unless the base representatives are jointly
  recoded.
  """
  if set(residue_codewords) != set(lift_labels):
    raise ValueError("codewords and lift labels must name the same residues")
  if not residue_codewords:
    raise ValueError("residue codebook must not be empty")
  base_widths = {len(tuple(word)) for word in residue_codewords.values()}
  lift_widths = {len(tuple(label)) for label in lift_labels.values()}
  if len(base_widths) != 1 or len(lift_widths) != 1:
    raise ValueError("base words and lift labels must have fixed widths")
  base_width = next(iter(base_widths))
  lift_width = next(iter(lift_widths))
  if lift_width < 1:
    raise ValueError("at least one lift coordinate is required")
  combined = {
    residue: tuple(int(bit) for bit in residue_codewords[residue])
    + tuple(int(bit) for bit in lift_labels[residue])
    for residue in residue_codewords
  }
  solution = recover_prime_radix_weights(modulus, combined)
  if solution is None:
    return None
  forced_zero = tuple(
    solution.particular[base_width + lift] == 0
    and all(
      direction[base_width + lift] == 0
      for direction in solution.nullspace
    )
    for lift in range(lift_width)
  )
  return PrimeRadixLiftAnalysis(
    solution, base_width, lift_width, forced_zero
  )


def limited_integer_basis(maximum: int) -> tuple[int, ...]:
  """Return a minimum-length subset-sum basis covering ``0..maximum``.

  Every bit pattern represents a value in the interval and every value in the
  interval is represented.  Duplicate representations are allowed.
  """
  if maximum < 0:
    raise ValueError("maximum must be nonnegative")
  if maximum == 0:
    return ()
  width = math.ceil(math.log2(maximum + 1))
  if width == 1:
    return (maximum,)
  return (
    *(1 << index for index in range(width - 1)),
    maximum + 1 - (1 << (width - 1)),
  )


def limited_residue_basis(modulus: int) -> tuple[int, ...]:
  """Return the bounded basis whose subset sums cover ``0..modulus-1``."""
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  return limited_integer_basis(modulus - 1)


def _distinct_prime_factors(value: int) -> tuple[int, ...]:
  factors: list[int] = []
  divisor = 2
  while divisor * divisor <= value:
    if value % divisor == 0:
      factors.append(divisor)
      while value % divisor == 0:
        value //= divisor
    divisor += 1 if divisor == 2 else 2
  if value > 1:
    factors.append(value)
  return tuple(factors)


def _least_primitive_root(modulus: int) -> int:
  order = modulus - 1
  factors = _distinct_prime_factors(order)
  for candidate in range(2, modulus):
    if all(
        pow(candidate, order // factor, modulus) != 1
        for factor in factors
    ):
      return candidate
  raise AssertionError("prime field has no primitive root")


def direct_prime_exponent_modular_multiplication_qubo(
    modulus: int,
    target: int = 1,
    *,
    primitive_root: int | None = None,
) -> PrimeExponentProductEncoding:
  """Generate a minimum-width zero-auxiliary prime product QUBO.

  Let ``g`` be a primitive root and ``target = g**t``.  A bounded basis
  encodes every exponent ``E`` in ``0..modulus-2``.  Interpret the left word
  as residue ``g**E_left`` and the right word as
  ``g**(t-E_right)``.  Then

      (E_left - E_right)**2

  is nonnegative, quadratic, and zero exactly on the fixed product relation.
  It uses ``ceil(log2(modulus-1))`` bits per operand and no auxiliaries.  The
  coefficients are independent of the nonzero target; only the right decoder
  changes.

  The important interface caveat is explicit in
  :class:`PrimeExponentProductEncoding`: these bits are multiplicative-log
  coordinates, not an affine radix for the residue itself.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  normalized_target = int(target) % modulus
  if normalized_target == 0:
    raise ValueError("target must be nonzero modulo the prime")
  root = (
    _least_primitive_root(modulus)
    if primitive_root is None else int(primitive_root) % modulus
  )
  order = modulus - 1
  if root == 0 or any(
      pow(root, order // factor, modulus) == 1
      for factor in _distinct_prime_factors(order)
  ):
    raise ValueError("primitive_root does not generate the unit group")
  target_log = next(
    exponent
    for exponent in range(order)
    if pow(root, exponent, modulus) == normalized_target
  )
  basis = limited_integer_basis(modulus - 2)
  signed_weights = (*basis, *(-weight for weight in basis))
  coefficients = (
    *(weight * weight for weight in signed_weights),
    *(
      2 * signed_weights[first] * signed_weights[second]
      for first in range(len(signed_weights))
      for second in range(first + 1, len(signed_weights))
    ),
    0,
  )
  qubo = ModularQuboEncoding(
    2 * len(basis),
    0,
    tuple(coefficients),
    message="(E_left - E_right)^2 in multiplicative-log coordinates",
  )
  result = PrimeExponentProductEncoding(
    modulus,
    normalized_target,
    root,
    target_log,
    basis,
    qubo,
  )
  verified, message = result.verify()
  if not verified:
    raise AssertionError(message)
  return result


def direct_power_of_two_exponent_product_qubo(
    exponent: int,
    target: int = 1,
) -> PowerTwoExponentProductEncoding:
  """Generate the linear-size multiplicative-coordinate relation modulo 2**r.

  Each operand uses one sign bit and ``r - 2`` binary exponent bits.  The
  right decoder incorporates ``target`` and inversion, so a sum of bitwise
  equality penalties is zero exactly on the requested unit product relation.

  The construction is useful as a sharp separation result: the modular
  relation itself has a linear, coefficient-two QUBO.  Connecting these
  nonlinear coordinates to ordinary binary factor bits remains a separate
  circuit problem and is intentionally not hidden by this API.
  """
  if exponent < 2:
    raise ValueError("exponent must be at least two")
  modulus = 1 << exponent
  target %= modulus
  if target % 2 == 0:
    raise ValueError("target must be odd")
  width = exponent - 1
  total = 2 * width
  pairs = {
    (bit, width + bit): -2 for bit in range(width)
  }
  sparse_terms = (
    *((bit, bit, 1) for bit in range(total)),
    *((left, right, coefficient)
      for (left, right), coefficient in pairs.items()),
  )
  # Preserve the established dense coefficient interface for small research
  # instances.  At cryptographic widths it would allocate O(r**2) zeros for
  # an O(r)-term relation, so expose the adjacency list directly instead.
  coefficients = (
    _assemble_coefficients(total, 0, [1] * total, pairs, 0)
    if total <= 512 else ()
  )
  result = PowerTwoExponentProductEncoding(
    exponent,
    target,
    ModularQuboEncoding(
      total,
      0,
      coefficients,
      message=(
        "bitwise equality in C2 x C(2**(r-2)) unit-group coordinates"
      ),
      sparse_terms=sparse_terms,
    ),
  )
  verified, message = result.verify()
  if not verified:
    raise AssertionError(message)
  return result


def covering_residue_bases(
    modulus: int,
    width: int | None = None,
    *,
    wrap: bool = False,
) -> Iterable[tuple[int, ...]]:
  """Enumerate sorted positive subset-sum bases covering every residue.

  With ``wrap=False``, the raw subset sums must contain ``0..modulus-1``;
  surplus bit patterns may still exceed the modulus.  With ``wrap=True``, only
  coverage modulo ``modulus`` is required.  Unit-scaled and permuted bases are
  intentionally left visible for research rather than prematurely quotiented.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if width is None:
    width = math.ceil(math.log2(modulus))
  if width < 1 or 1 << width < modulus:
    raise ValueError("basis width cannot cover the requested modulus")
  if not wrap:
    # A sorted positive sequence covers the complete integer interval
    # 0..S precisely while each new weight is at most the already covered
    # prefix plus one.  Exploiting that characterization avoids testing every
    # multiset and rebuilding all 2**width subset sums for each candidate.
    target = modulus - 1

    def visit(prefix: tuple[int, ...], covered: int):
      if len(prefix) == width:
        if covered >= target:
          yield prefix
        return
      remaining_after = width - len(prefix) - 1
      minimum = prefix[-1] if prefix else 1
      maximum = modulus - 1
      if covered < target:
        maximum = min(maximum, covered + 1)
      for weight in range(minimum, maximum + 1):
        new_covered = covered + weight
        if new_covered < target:
          # Even repeatedly taking the largest gap-free next weight cannot
          # reach the requested interval, so this whole prefix is impossible.
          possible = (new_covered + 1) * (1 << remaining_after) - 1
          if possible < target:
            continue
        yield from visit(prefix + (weight,), new_covered)

    yield from visit((), 0)
    return
  full_mask = (1 << modulus) - 1
  for basis in itertools.combinations_with_replacement(
      range(1, modulus), width
  ):
    represented = 1
    for weight in basis:
      shift = weight % modulus
      shifted = (
        (represented << shift) | (represented >> (modulus - shift))
      ) & full_mask
      represented |= shifted
    if represented == full_mask:
      yield basis


def canonical_unit_scaled_basis(
    modulus: int, basis: Sequence[int]
) -> tuple[int, ...]:
  """Canonicalize a residue basis under unit scaling and permutation."""
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  normalized = tuple(weight % modulus for weight in basis)
  if not normalized or any(weight == 0 for weight in normalized):
    raise ValueError("basis weights must be nonzero modulo the modulus")
  return min(
    tuple(sorted((unit * weight) % modulus for weight in normalized))
    for unit in range(1, modulus) if math.gcd(unit, modulus) == 1
  )


def covering_residue_basis_orbits(
    modulus: int,
    width: int | None = None,
    *,
    wrap: bool = True,
) -> tuple[tuple[int, ...], ...]:
  """Return one covering-basis representative per unit-scaling orbit."""
  return tuple(sorted({
    canonical_unit_scaled_basis(modulus, basis)
    for basis in covering_residue_bases(modulus, width, wrap=wrap)
  }))


def _subset_sum(bits: Sequence[int | bool], weights: Sequence[int]) -> int:
  return sum(int(bit) * weight for bit, weight in zip(bits, weights))


def _representatives(
    modulus: int, basis: Sequence[int]
) -> dict[int, tuple[tuple[int, ...], ...]]:
  result: dict[int, list[tuple[int, ...]]] = {
    residue: [] for residue in range(modulus)
  }
  for bits in itertools.product((0, 1), repeat=len(basis)):
    result[_subset_sum(bits, basis) % modulus].append(bits)
  return {residue: tuple(rows) for residue, rows in result.items()}


@dataclass(frozen=True)
class RadixCarryGraph:
  """Layered graph of Boolean radix words for consecutive residues.

  Layer ``r`` contains every raw word representing ``r``.  Edges join words
  in consecutive residue layers and are weighted by their Hamming distance,
  which is the exact number of bit changes made by that radix carry.  This
  turns representative selection into a small shortest-path problem rather
  than treating every residue word independently.
  """

  modulus: int
  basis: tuple[int, ...]
  layers: tuple[tuple[tuple[int, ...], ...], ...]

  @classmethod
  def build(
      cls, modulus: int, basis: Sequence[int]
  ) -> "RadixCarryGraph":
    if modulus < 2:
      raise ValueError("modulus must be at least two")
    normalized = tuple(int(weight) for weight in basis)
    if not normalized or any(weight <= 0 for weight in normalized):
      raise ValueError("radix weights must be positive")
    representatives = _representatives(modulus, normalized)
    missing = [
      residue for residue, words in representatives.items() if not words
    ]
    if missing:
      raise ValueError(f"basis misses residues {missing}")
    return cls(
      modulus,
      normalized,
      tuple(representatives[residue] for residue in range(modulus)),
    )

  @staticmethod
  def edge_cost(
      first: Sequence[int], second: Sequence[int]
  ) -> int:
    if len(first) != len(second):
      raise ValueError("carry-graph words must have equal width")
    return sum(left != right for left, right in zip(first, second))

  def shortest_walk(
      self, *, cyclic: bool = False
  ) -> tuple[int, tuple[tuple[int, ...], ...]]:
    """Return a minimum-Hamming walk through residues in numeric order."""
    best_result = None
    for start in self.layers[0]:
      states = {start: (0, (start,))}
      for layer in self.layers[1:]:
        next_states = {}
        for word in layer:
          next_states[word] = min(
            (
              cost + self.edge_cost(previous, word),
              path + (word,),
            )
            for previous, (cost, path) in states.items()
          )
        states = next_states
      for final, (cost, path) in states.items():
        if cyclic:
          cost += self.edge_cost(final, start)
        candidate = cost, path
        if best_result is None or candidate < best_result:
          best_result = candidate
    if best_result is None:  # pragma: no cover - build() guarantees layers
      raise RuntimeError("empty radix carry graph")
    return best_result


def _covered_residues(
    modulus: int, basis: Sequence[int]
) -> frozenset[int]:
  """Return subset-sum residues without enumerating Boolean words.

  This dynamic program is essential for expanded inverse-polynomial radices:
  their width can be much larger than ``log2(modulus)`` even though residue
  coverage remains a tiny finite-state calculation.
  """
  reachable = {0}
  for weight in basis:
    reachable |= {
      (residue + int(weight)) % modulus for residue in tuple(reachable)
    }
    if len(reachable) == modulus:
      break
  return frozenset(reachable)


def canonical_modular_target(modulus: int, target: int) -> tuple[int, int]:
  """Return ``(gcd_class, unit_lift)`` for a fixed modular target.

  The returned unit is coprime to ``modulus`` and satisfies
  ``gcd_class * unit == target (mod modulus)``.  Multiplying one operand's
  residue basis by this unit reduces the target to its gcd class.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  target %= modulus
  divisor = math.gcd(modulus, target)
  if target == 0:
    return modulus, 1
  reduced_modulus = modulus // divisor
  reduced_target = target // divisor
  for unit in range(reduced_target, modulus, reduced_modulus):
    if math.gcd(unit, modulus) == 1:
      if divisor * unit % modulus != target:
        raise AssertionError("invalid modular unit lift")
      return divisor, unit
  raise AssertionError("a modular unit lift must exist")


def unit_retargeted_problem(
    modulus: int,
    target: int,
    left_basis: Sequence[int],
    right_basis_for_one: Sequence[int],
) -> "ExistentialModularMultiplicationProblem":
  """Reuse a target-one certificate for any unit target.

  Scaling the right basis by ``target`` changes ``X*Y == 1`` into
  ``X*(target*Y) == target`` without changing any QUBO coefficient or witness
  bit pattern.
  """
  target %= modulus
  if math.gcd(modulus, target) != 1:
    raise ValueError("target must be a unit modulo the modulus")
  scaled_right = tuple(
    (target * weight) % modulus or modulus
    for weight in right_basis_for_one
  )
  return ExistentialModularMultiplicationProblem(
    modulus,
    target,
    tuple(left_basis),
    scaled_right,
  )


def unit_retargeted_affine_problem(
    problem: AffineModularMultiplicationProblem,
    target: int,
) -> AffineModularMultiplicationProblem:
  """Retarget an affine leaf between unit targets without changing its QUBO.

  If the source relation is ``X*Y == s`` and both ``s`` and the requested
  target ``t`` are units, multiplying the complete right affine decoder by
  ``t/s`` changes the relation to ``X*Y' == t``.  This scales both the right
  offset and every right direction.  The raw Boolean words, QUBO
  coefficients, coefficient bound, sparsity, and zero-witness pattern are
  unchanged.
  """
  modulus = problem.modulus
  source = problem.target % modulus
  target %= modulus
  if math.gcd(source, modulus) != 1 or math.gcd(target, modulus) != 1:
    raise ValueError("source and target must be units modulo the modulus")
  scale = target * pow(source, -1, modulus) % modulus
  return AffineModularMultiplicationProblem(
    modulus=modulus,
    target=target,
    left_offset=problem.left_offset,
    left_basis=problem.left_basis,
    right_offset=scale * problem.right_offset % modulus,
    right_basis=tuple(
      scale * weight % modulus or modulus
      for weight in problem.right_basis
    ),
    _coverage_proved=problem._coverage_proved,
  )


def gcd_class_retargeted_problem(
    modulus: int,
    target: int,
    left_basis: Sequence[int],
    right_basis_for_gcd_class: Sequence[int],
) -> "ExistentialModularMultiplicationProblem":
  """Retarget one gcd-class construction to any equivalent fixed target.

  If ``d = gcd(modulus, target)``, :func:`canonical_modular_target`
  supplies a unit ``u`` with ``d*u == target (mod modulus)``.  A certificate
  for ``X*Y == d`` therefore becomes a certificate for ``X*(u*Y) == target``
  simply by scaling the right residue basis.  Its QUBO coefficients and raw
  zero-witness bit strings are unchanged.

  Consequently a complete fixed-``modulus`` table needs at most one compact
  construction per divisor/gcd class, not one independently synthesized
  construction for every target.
  """
  divisor, unit = canonical_modular_target(modulus, target)
  scaled_right = tuple(
    (unit * weight) % modulus or modulus
    for weight in right_basis_for_gcd_class
  )
  return ExistentialModularMultiplicationProblem(
    modulus,
    target,
    tuple(left_basis),
    scaled_right,
  )


@dataclass(frozen=True)
class ExistentialModularMultiplicationProblem:
  """Compact residue-codebook problem for ``X*Y == target (mod modulus)``.

  Bases are interpreted little-endian by position, but their weights may be
  arbitrary.  They must cover every residue modulo ``modulus``.  A semantic
  valid pair may have many bit representatives; at least one representative
  must attain zero QUBO energy, while all invalid semantic pairs are positive.
  """

  modulus: int
  target: int
  left_basis: tuple[int, ...]
  right_basis: tuple[int, ...]
  _coverage_proved: bool = field(
    default=False, repr=False, compare=False
  )

  def __post_init__(self) -> None:
    if self.modulus < 2:
      raise ValueError("modulus must be at least two")
    if not self.left_basis or not self.right_basis:
      raise ValueError("both residue bases must be nonempty")
    if any(weight <= 0 for weight in self.left_basis + self.right_basis):
      raise ValueError("residue-basis weights must be positive")
    if not self._coverage_proved:
      for name, basis in (
          ("left", self.left_basis), ("right", self.right_basis)
      ):
        missing = set(range(self.modulus)) - _covered_residues(
          self.modulus, basis
        )
        if missing:
          raise ValueError(f"{name} basis misses residues {sorted(missing)}")
    object.__setattr__(self, "target", self.target % self.modulus)

  @property
  def n(self) -> int:
    return len(self.left_basis) + len(self.right_basis)

  def residues(self, original: Sequence[int | bool]) -> tuple[int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    split = len(self.left_basis)
    return (
      _subset_sum(original[:split], self.left_basis) % self.modulus,
      _subset_sum(original[split:], self.right_basis) % self.modulus,
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    left, right = self.residues(original)
    return left * right % self.modulus == self.target

  def semantic_groups(self) -> Mapping[
      tuple[int, int], tuple[tuple[int, ...], ...]
  ]:
    left = _representatives(self.modulus, self.left_basis)
    right = _representatives(self.modulus, self.right_basis)
    return {
      (left_residue, right_residue): tuple(
        left_bits + right_bits
        for left_bits in left[left_residue]
        for right_bits in right[right_residue]
      )
      for left_residue in range(self.modulus)
      for right_residue in range(self.modulus)
      if left_residue * right_residue % self.modulus == self.target
    }

  def canonical_codebook(
      self, policy: str = "minimum_hamming"
  ) -> Mapping[tuple[int, int], tuple[int, ...]]:
    """Choose one deterministic bit representative of each semantic pair."""
    def key(bits: tuple[int, ...]):
      if policy == "lexicographic":
        return bits
      if policy == "reverse_lexicographic":
        return tuple(1 - bit for bit in bits)
      if policy == "minimum_hamming":
        return sum(bits), bits
      if policy == "maximum_hamming":
        return -sum(bits), bits
      raise ValueError(f"unknown representative policy {policy!r}")

    return {
      semantic: min(rows, key=key)
      for semantic, rows in self.semantic_groups().items()
    }


@dataclass(frozen=True)
class ExistentialModularSquareProblem:
  """Compact residue-codebook problem for ``Y == X**2 (mod modulus)``.

  The input basis must cover every residue.  The output basis only needs to
  cover the quadratic residues because no other output value is semantically
  valid.  As with fixed multiplication, duplicate raw representations are
  existential: one zero-energy representative is required for every
  ``(X, X**2)`` pair.
  """

  modulus: int
  input_basis: tuple[int, ...]
  output_basis: tuple[int, ...]

  def __post_init__(self) -> None:
    if self.modulus < 2:
      raise ValueError("modulus must be at least two")
    if not self.input_basis or not self.output_basis:
      raise ValueError("both residue bases must be nonempty")
    if any(weight <= 0 for weight in self.input_basis + self.output_basis):
      raise ValueError("residue-basis weights must be positive")
    missing_inputs = set(range(self.modulus)) - _covered_residues(
      self.modulus, self.input_basis
    )
    if missing_inputs:
      raise ValueError(
        f"input basis misses residues {sorted(missing_inputs)}"
      )
    quadratic_residues = {
      value * value % self.modulus for value in range(self.modulus)
    }
    missing_outputs = quadratic_residues - _covered_residues(
      self.modulus, self.output_basis
    )
    if missing_outputs:
      raise ValueError(
        f"output basis misses quadratic residues {sorted(missing_outputs)}"
      )

  @property
  def n(self) -> int:
    return len(self.input_basis) + len(self.output_basis)

  def residues(self, original: Sequence[int | bool]) -> tuple[int, int]:
    if len(original) != self.n:
      raise ValueError(f"expected {self.n} original bits")
    split = len(self.input_basis)
    return (
      _subset_sum(original[:split], self.input_basis) % self.modulus,
      _subset_sum(original[split:], self.output_basis) % self.modulus,
    )

  def is_valid(self, original: Sequence[int | bool]) -> bool:
    operand, output = self.residues(original)
    return operand * operand % self.modulus == output

  def semantic_groups(self) -> Mapping[
      tuple[int, int], tuple[tuple[int, ...], ...]
  ]:
    inputs = _representatives(self.modulus, self.input_basis)
    outputs = _representatives(self.modulus, self.output_basis)
    return {
      (operand, operand * operand % self.modulus): tuple(
        input_bits + output_bits
        for input_bits in inputs[operand]
        for output_bits in outputs[operand * operand % self.modulus]
      )
      for operand in range(self.modulus)
    }

  def canonical_codebook(
      self, policy: str = "minimum_hamming"
  ) -> Mapping[tuple[int, int], tuple[int, ...]]:
    """Choose one deterministic bit representative of each semantic pair."""
    def key(bits: tuple[int, ...]):
      if policy == "lexicographic":
        return bits
      if policy == "reverse_lexicographic":
        return tuple(1 - bit for bit in bits)
      if policy == "minimum_hamming":
        return sum(bits), bits
      if policy == "maximum_hamming":
        return -sum(bits), bits
      raise ValueError(f"unknown representative policy {policy!r}")

    return {
      semantic: min(rows, key=key)
      for semantic, rows in self.semantic_groups().items()
    }


def find_disjoint_three_cycle_trade(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
) -> ModularQuadraticTrade | None:
  """Find a six-row no-auxiliary obstruction without LP or SAT.

  A directed three-cycle reassigns the right codewords among three selected
  valid pairs.  It preserves the multisets of left and right codewords, so all
  constant, linear, within-left, and within-right quadratic moments cancel.
  Two vertex-disjoint cycles whose cross-moment deltas are opposites therefore
  give equal complete quadratic feature sums.  If every reassigned pair is
  invalid, zero energy on the original six rows contradicts positive energy
  on the reassigned six rows.
  """
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  for semantic, original in normalized.items():
    if original not in groups[semantic]:
      raise ValueError(f"invalid codebook representative for {semantic}")

  semantics = tuple(sorted(normalized))
  rows = tuple(normalized[semantic] for semantic in semantics)
  split = len(problem.left_basis)
  left = tuple(row[:split] for row in rows)
  right = tuple(row[split:] for row in rows)
  by_delta: dict[tuple[int, ...], list[tuple[int, int, int]]] = {}

  for chosen in itertools.combinations(range(len(rows)), 3):
    first, second, third = chosen
    for cycle in ((first, second, third), (first, third, second)):
      reassigned = tuple(
        left[cycle[index]] + right[cycle[(index + 1) % 3]]
        for index in range(3)
      )
      if any(problem.is_valid(row) for row in reassigned):
        continue
      delta = tuple(
        sum(
          left[index][left_bit] * right[index][right_bit]
          for index in cycle
        ) - sum(
          left[cycle[index]][left_bit]
          * right[cycle[(index + 1) % 3]][right_bit]
          for index in range(3)
        )
        for left_bit in range(split)
        for right_bit in range(len(problem.right_basis))
      )
      opposite = tuple(-value for value in delta)
      for previous in by_delta.get(opposite, ()):
        if set(previous).isdisjoint(cycle):
          cycles = (previous, cycle)
          zero_rows = tuple(
            rows[index] for component in cycles for index in component
          )
          invalid_rows = tuple(
            left[component[index]]
            + right[component[(index + 1) % 3]]
            for component in cycles for index in range(3)
          )
          zero_moments = tuple(sum(values) for values in zip(*(
            _features(row, ()) for row in zero_rows
          )))
          invalid_moments = tuple(sum(values) for values in zip(*(
            _features(row, ()) for row in invalid_rows
          )))
          if zero_moments != invalid_moments:
            raise AssertionError("invalid quadratic-trade moment identity")
          return ModularQuadraticTrade(zero_rows, invalid_rows)
      by_delta.setdefault(delta, []).append(cycle)
  return None


def find_disjoint_cycle_trade(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
    *,
    cycle_lengths: Sequence[int] = (2, 3),
) -> ModularQuadraticTrade | None:
  """Find one or two disjoint invalid cycles with cancelling cross moments."""
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  for semantic, original in normalized.items():
    if original not in groups[semantic]:
      raise ValueError(f"invalid codebook representative for {semantic}")
  if not cycle_lengths or any(length < 2 for length in cycle_lengths):
    raise ValueError("cycle lengths must all be at least two")

  semantics = tuple(sorted(normalized))
  rows = tuple(normalized[semantic] for semantic in semantics)
  split = len(problem.left_basis)
  left = tuple(row[:split] for row in rows)
  right = tuple(row[split:] for row in rows)
  by_delta: dict[tuple[int, ...], list[tuple[int, ...]]] = {}

  def make_trade(cycles: tuple[tuple[int, ...], ...]):
    zero_rows = tuple(
      rows[index] for cycle in cycles for index in cycle
    )
    invalid_rows = tuple(
      left[cycle[index]] + right[cycle[(index + 1) % len(cycle)]]
      for cycle in cycles for index in range(len(cycle))
    )
    zero_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in zero_rows
    )))
    invalid_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in invalid_rows
    )))
    if zero_moments != invalid_moments:
      raise AssertionError("invalid quadratic-trade moment identity")
    return ModularQuadraticTrade(zero_rows, invalid_rows)

  for length in sorted(set(cycle_lengths)):
    for chosen in itertools.combinations(range(len(rows)), length):
      first, tail = chosen[0], chosen[1:]
      for ordering in itertools.permutations(tail):
        cycle = (first,) + ordering
        reassigned = tuple(
          left[cycle[index]] + right[cycle[(index + 1) % length]]
          for index in range(length)
        )
        if any(problem.is_valid(row) for row in reassigned):
          continue
        delta = tuple(
          sum(
            left[index][left_bit] * right[index][right_bit]
            for index in cycle
          ) - sum(
            left[cycle[index]][left_bit]
            * right[cycle[(index + 1) % length]][right_bit]
            for index in range(length)
          )
          for left_bit in range(split)
          for right_bit in range(len(problem.right_basis))
        )
        if not any(delta):
          return make_trade((cycle,))
        opposite = tuple(-value for value in delta)
        for previous in by_delta.get(opposite, ()):
          if set(previous).isdisjoint(cycle):
            return make_trade((previous, cycle))
        by_delta.setdefault(delta, []).append(cycle)
  return None


def find_disjoint_subcube_trade(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
) -> ModularQuadraticTrade | None:
  """Find opposite parity halves of a three-dimensional Boolean subcube.

  The three direction masks must have disjoint supports.  Every coordinate is
  then affine in at most one cube direction, so the even- and odd-parity halves
  have identical moments through degree two.
  """
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  zero_rows = tuple(normalized[semantic] for semantic in sorted(normalized))
  width = problem.n
  encoded = tuple(sum(bit << index for index, bit in enumerate(row))
                  for row in zero_rows)

  for chosen in itertools.combinations(range(len(zero_rows)), 4):
    values = tuple(encoded[index] for index in chosen)
    if values[0] ^ values[1] ^ values[2] ^ values[3]:
      continue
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
    if any(directions[i] & directions[j]
           for i in range(3) for j in range(i)):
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
    invalid_rows = tuple(
      tuple((value >> index) & 1 for index in range(width))
      for value in opposite_values
    )
    if any(problem.is_valid(row) for row in invalid_rows):
      continue
    selected_rows = tuple(zero_rows[index] for index in chosen)
    zero_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in selected_rows
    )))
    invalid_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in invalid_rows
    )))
    if zero_moments != invalid_moments:
      raise AssertionError("invalid subcube-trade moment identity")
    return ModularQuadraticTrade(selected_rows, invalid_rows)
  return None


def find_balanced_coordinate_flip_trades(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
    *,
    half_sizes: Sequence[int] = (2, 3),
    require_complete: bool = True,
    maximum: int = 1,
) -> tuple[ModularQuadraticTrade, ...]:
  """Find a bounded batch of equal-moment coordinate-flip trades.

  Split selected zero rows according to coordinate ``j``.  If equally sized
  subsets from the ``j=0`` and ``j=1`` sides have identical coordinate sums
  everywhere except at ``j``, toggling ``j`` on all selected rows preserves
  the sum of every Boolean monomial of degree at most two.  When every toggled
  row is semantically invalid this is an exact QUBO obstruction.

  The six-row ``p=41`` circuit motivating this recognizer has half-size three.
  Enumerating small subset sums makes the test polynomial in the codebook size
  for each fixed half-size and avoids an LP or SAT call.  Setting
  ``require_complete=False`` applies the same exact moment identity to a
  partial semantic core; completeness is not needed for soundness.
  """
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if require_complete and set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  if not set(normalized) <= set(groups):
    raise ValueError("codebook contains an invalid semantic pair")
  for semantic, original in normalized.items():
    if original not in groups[semantic]:
      raise ValueError(f"invalid codebook representative for {semantic}")
  sizes = tuple(sorted(set(int(size) for size in half_sizes)))
  if not sizes or any(size < 1 for size in sizes):
    raise ValueError("coordinate-flip half-sizes must be positive")
  if maximum < 1:
    raise ValueError("maximum trade count must be positive")

  rows = tuple(normalized[semantic] for semantic in sorted(normalized))
  result = []
  supports = set()
  # Exhaust the cheaper smaller families globally before trying a larger
  # subset at any coordinate.  Keeping ``size`` outermost matters in CEGAR:
  # a half-size-four scan is roughly an order of magnitude dearer at p=83,
  # while a half-size-three obstruction may live at a later coordinate.
  for size in sizes:
    coordinate_sides = []
    for coordinate in range(problem.n):
      # A selected row can participate only when flipping this coordinate
      # makes it invalid.  This is a necessary condition for the final trade,
      # so apply it before the combinatorial subset enumeration instead of
      # discovering the valid toggled row after an equal-sum collision.  The
      # reduction is especially material for half-size five.
      flippable = tuple(
        not problem.is_valid(
          row[:coordinate]
          + (1 - row[coordinate],)
          + row[coordinate + 1:]
        )
        for row in rows
      )
      sides = {
        bit: tuple(index for index, row in enumerate(rows)
                   if row[coordinate] == bit and flippable[index])
        for bit in (0, 1)
      }
      if any(len(sides[bit]) < size for bit in (0, 1)):
        continue
      combination_counts = tuple(
        math.comb(len(sides[bit]), size) for bit in (0, 1)
      )
      coordinate_sides.append((
        max(combination_counts),
        sum(combination_counts),
        coordinate,
        sides,
      ))
    # Clause soundness is independent of coordinate order.  Trying the
    # cheapest exact subset enumerations first is decisive for the first
    # larger family at p=83: half-size-six coordinates range from 4.5 million
    # to almost 100 million combinations on one usable side.  CEGAR normally
    # reaches its requested batch before the expensive tail is needed.
    for _, _, coordinate, sides in sorted(coordinate_sides):
      # Pack the coordinate-sum vector as one mixed-radix integer.  Every
      # digit is in 0..size, so base ``size + 1`` is collision-free.  This
      # avoids rebuilding an (n - 1)-tuple for every subset; at half-size
      # four it cuts the dominant p=83 recognizer cost substantially.
      signature_base = size + 1
      other_coordinates = tuple(
        other for other in range(problem.n) if other != coordinate
      )
      coordinate_weights = tuple(
        signature_base ** rank for rank in range(len(other_coordinates))
      )
      row_signatures = tuple(
        sum(
          row[other] * weight
          for other, weight in zip(other_coordinates, coordinate_weights)
        )
        for row in rows
      )

      def matched_choices():
        """Yield equal-signature pairs, vectorizing bounded enumerations."""
        combination_counts = tuple(
          math.comb(len(sides[bit]), size) for bit in (0, 1)
        )
        maximum_signature = size * sum(coordinate_weights)
        vectorized = (
          max(combination_counts) <= 20_000_000
          and maximum_signature <= (1 << 63) - 1
        )
        if not vectorized:
          by_sum: dict[int, list[tuple[int, ...]]] = {}
          for chosen in itertools.combinations(sides[0], size):
            signature = sum(row_signatures[index] for index in chosen)
            by_sum.setdefault(signature, []).append(chosen)
          for chosen_one in itertools.combinations(sides[1], size):
            signature = sum(row_signatures[index] for index in chosen_one)
            for chosen_zero in by_sum.get(signature, ()):
              yield chosen_zero, chosen_one
          return

        # itertools emits the combinations in C; np.fromiter packs their
        # indices without constructing hundreds of thousands of Python
        # tuples.  Signature formation, sorting, and intersection then stay
        # in vectorized integer kernels.  This preserves exhaustive exactness
        # and only changes enumeration order.
        import numpy as np

        choices = []
        signatures = []
        for bit, count in zip((0, 1), combination_counts):
          choice_dtype = (
            np.int16 if len(sides[bit]) <= np.iinfo(np.int16).max
            else np.int32
          )
          local_choices = np.fromiter(
            itertools.chain.from_iterable(
              itertools.combinations(range(len(sides[bit])), size)
            ),
            dtype=choice_dtype,
            count=count * size,
          ).reshape(count, size)
          local_row_signatures = np.asarray(
            [row_signatures[index] for index in sides[bit]],
            dtype=np.int64,
          )
          local_signatures = local_row_signatures[local_choices].sum(axis=1)
          choices.append(local_choices)
          signatures.append(local_signatures)

        # Sort only the smaller combination side.  Radix codebooks often
        # produce very uneven coordinate populations (for example 15/67 at
        # p=83), where sorting the 9.6-million-entry side dominates the scan.
        # Vectorized binary searches probe every large-side signature against
        # the exact small-side lookup without allocating a large sort order.
        small_bit = min((0, 1), key=lambda bit: combination_counts[bit])
        large_bit = 1 - small_bit
        small_order = np.argsort(signatures[small_bit], kind="stable")
        sorted_small = signatures[small_bit][small_order]
        positions = np.searchsorted(sorted_small, signatures[large_bit])
        bounded = positions < len(sorted_small)
        matched = np.zeros(len(positions), dtype=bool)
        matched[bounded] = (
          sorted_small[positions[bounded]]
          == signatures[large_bit][bounded]
        )
        for large_index in np.flatnonzero(matched):
          signature = signatures[large_bit][large_index]
          start = np.searchsorted(sorted_small, signature, side="left")
          stop = np.searchsorted(sorted_small, signature, side="right")
          large_choice = tuple(
            sides[large_bit][int(index)]
            for index in choices[large_bit][large_index]
          )
          for small_index in small_order[start:stop]:
            small_choice = tuple(
              sides[small_bit][int(index)]
              for index in choices[small_bit][small_index]
            )
            if small_bit == 0:
              yield small_choice, large_choice
            else:
              yield large_choice, small_choice

      for chosen_zero, chosen_one in matched_choices():
        selected_rows = tuple(
          rows[index] for index in chosen_zero + chosen_one
        )
        invalid_rows = tuple(
          row[:coordinate] + (1 - row[coordinate],) + row[coordinate + 1:]
          for row in selected_rows
        )
        if any(problem.is_valid(row) for row in invalid_rows):
          continue
        zero_moments = tuple(sum(values) for values in zip(*(
          _features(row, ()) for row in selected_rows
        )))
        invalid_moments = tuple(sum(values) for values in zip(*(
          _features(row, ()) for row in invalid_rows
        )))
        if zero_moments != invalid_moments:
          raise AssertionError(
            "invalid balanced coordinate-flip moment identity"
          )
        support = tuple(sorted(selected_rows))
        if support in supports:
          continue
        supports.add(support)
        result.append(ModularQuadraticTrade(selected_rows, invalid_rows))
        if len(result) >= maximum:
          return tuple(result)
  return tuple(result)


def find_balanced_coordinate_flip_trade(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
    *,
    half_sizes: Sequence[int] = (2, 3),
    require_complete: bool = True,
) -> ModularQuadraticTrade | None:
  """Return the first balanced coordinate-flip obstruction, if any."""
  trades = find_balanced_coordinate_flip_trades(
    problem,
    codebook,
    half_sizes=half_sizes,
    require_complete=require_complete,
    maximum=1,
  )
  return trades[0] if trades else None


def exact_one_auxiliary_parity_trade_certificate(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
) -> ModularAuxiliaryParityCertificate | None:
  """Prove that no one-bit lift can expose the selected codebook.

  The routine enumerates exact small obstruction families: invalid two-cycle
  re-pairings, pairs of disjoint re-pairings with opposite cross moments, and
  opposite halves of disjoint-direction three-cubes.  For every candidate it
  exhaustively verifies the following lifted fact: the invalid rows can match
  all degree-two moments with one auxiliary bit exactly when the selected
  witness colors have even parity.  Avoiding that trade therefore requires an
  odd-parity equation on its semantic pairs.

  Gaussian elimination over GF(2) is then applied to all distinct equations.
  A returned certificate contains an explicit subset XORing to ``0 = 1``.
  Consequently every possible one-bit coloring leaves at least one exact
  lifted trade, which is a rigorous lower bound for this fixed radix/codebook.
  ``None`` only says that these two trade families do not prove the bound.
  """
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  for semantic, original in normalized.items():
    if original not in groups[semantic]:
      raise ValueError(f"invalid codebook representative for {semantic}")

  semantics = tuple(sorted(normalized))
  rows = tuple(normalized[semantic] for semantic in semantics)
  row_index = {row: index for index, row in enumerate(rows)}
  split = len(problem.left_basis)
  left = tuple(row[:split] for row in rows)
  right = tuple(row[split:] for row in rows)
  by_support: dict[int, ModularQuadraticTrade] = {}

  def add_if_parity_trade(trade: ModularQuadraticTrade) -> None:
    try:
      support = tuple(row_index[row] for row in trade.zero_rows)
    except KeyError as error:
      raise AssertionError("trade contains a non-codebook zero row") from error
    if len(set(support)) != len(support):
      return
    mask = sum(1 << index for index in support)
    if mask in by_support:
      return
    zero_original_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in trade.zero_rows
    )))
    invalid_original_moments = tuple(sum(values) for values in zip(*(
      _features(row, ()) for row in trade.invalid_rows
    )))
    if zero_original_moments != invalid_original_moments:
      raise AssertionError("candidate is not an exact quadratic trade")

    surviving: set[tuple[int, ...]] = set()
    for colors in itertools.product((0, 1), repeat=len(trade.zero_rows)):
      zero_moments = tuple(sum(values) for values in zip(*(
        _features(row, (color,))
        for row, color in zip(trade.zero_rows, colors)
      )))
      for invalid_colors in itertools.product(
          (0, 1), repeat=len(trade.invalid_rows)
      ):
        invalid_moments = tuple(sum(values) for values in zip(*(
          _features(row, (color,))
          for row, color in zip(trade.invalid_rows, invalid_colors)
        )))
        if zero_moments == invalid_moments:
          surviving.add(colors)
          break
    expected = {
      colors for colors in itertools.product(
        (0, 1), repeat=len(trade.zero_rows)
      ) if sum(colors) % 2 == 0
    }
    if surviving != expected:
      return
    by_support[mask] = trade

  by_delta: dict[tuple[int, ...], list[tuple[int, int]]] = {}
  for first, second in itertools.combinations(range(len(rows)), 2):
    invalid_rows = (
      left[first] + right[second],
      left[second] + right[first],
    )
    if any(problem.is_valid(row) for row in invalid_rows):
      continue
    delta = tuple(
      left[first][left_bit] * right[first][right_bit]
      + left[second][left_bit] * right[second][right_bit]
      - left[first][left_bit] * right[second][right_bit]
      - left[second][left_bit] * right[first][right_bit]
      for left_bit in range(split)
      for right_bit in range(len(problem.right_basis))
    )
    if not any(delta):
      add_if_parity_trade(ModularQuadraticTrade(
        (rows[first], rows[second]), invalid_rows
      ))
    opposite = tuple(-value for value in delta)
    for previous_first, previous_second in by_delta.get(opposite, ()):
      if len({first, second, previous_first, previous_second}) != 4:
        continue
      previous_invalid = (
        left[previous_first] + right[previous_second],
        left[previous_second] + right[previous_first],
      )
      add_if_parity_trade(ModularQuadraticTrade(
        (
          rows[previous_first], rows[previous_second],
          rows[first], rows[second],
        ),
        (*previous_invalid, *invalid_rows),
      ))
    by_delta.setdefault(delta, []).append((first, second))

  encoded = tuple(
    sum(bit << index for index, bit in enumerate(row)) for row in rows
  )
  for chosen in itertools.combinations(range(len(rows)), 4):
    values = tuple(encoded[index] for index in chosen)
    if values[0] ^ values[1] ^ values[2] ^ values[3]:
      continue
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
    if any(directions[first_index] & directions[second_index]
           for first_index in range(3)
           for second_index in range(first_index)):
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
    invalid_rows = tuple(
      tuple((value >> index) & 1 for index in range(problem.n))
      for value in opposite_values
    )
    if any(problem.is_valid(row) for row in invalid_rows):
      continue
    add_if_parity_trade(ModularQuadraticTrade(
      tuple(rows[index] for index in chosen), invalid_rows
    ))

  masks = tuple(sorted(by_support))
  pivots: dict[int, tuple[int, int]] = {}
  contradiction = 0
  for equation, mask in enumerate(masks):
    row = mask | (1 << len(semantics))
    provenance = 1 << equation
    while row & ((1 << len(semantics)) - 1):
      pivot = (row & ((1 << len(semantics)) - 1)).bit_length() - 1
      if pivot not in pivots:
        pivots[pivot] = row, provenance
        break
      previous, previous_provenance = pivots[pivot]
      row ^= previous
      provenance ^= previous_provenance
    else:
      if (row >> len(semantics)) & 1:
        contradiction = provenance
        break
  if not contradiction:
    return None
  contradiction_equations = tuple(
    index for index in range(len(masks)) if (contradiction >> index) & 1
  )
  if (
      len(contradiction_equations) % 2 != 1
      or any(
        sum((mask >> variable) & 1
            for index, mask in enumerate(masks)
            if index in contradiction_equations) % 2
        for variable in range(len(semantics))
      )
  ):
    raise AssertionError("invalid GF(2) parity contradiction")
  equations = tuple(
    tuple(semantics[index] for index in range(len(semantics))
          if (mask >> index) & 1)
    for mask in masks
  )
  return ModularAuxiliaryParityCertificate(
    equations,
    contradiction_equations,
    tuple(by_support[mask] for mask in masks),
  )


def _coefficient_count(n: int, nsubs: int) -> int:
  total = n + nsubs
  return total * (total + 1) // 2 + 1


def _features(
    original: Sequence[int | bool], auxiliary: Sequence[int | bool]
) -> tuple[int, ...]:
  n, nsubs = len(original), len(auxiliary)
  return (
    *(int(value) for value in original),
    *(int(original[first]) * int(original[second])
      for first in range(n) for second in range(first + 1, n)),
    *(int(original[index]) * int(auxiliary[substitution])
      for substitution in range(nsubs) for index in range(n)),
    *(int(value) for value in auxiliary),
    *(int(auxiliary[first]) * int(auxiliary[second])
      for first in range(nsubs)
      for second in range(first + 1, nsubs)),
    1,
  )


def qubo_energy(
    coefficients: Sequence[int | float],
    original: Sequence[int | bool],
    auxiliary: Sequence[int | bool] = (),
) -> float:
  """Evaluate a QUBO in CryptoQUBO's standard coefficient ordering."""
  features = _features(original, auxiliary)
  if len(coefficients) != len(features):
    raise ValueError(f"expected {len(features)} coefficients")
  return sum(coefficient * feature for coefficient, feature in zip(
    coefficients, features
  ))


def _assemble_coefficients(
    n: int,
    nsubs: int,
    linear: Sequence[int | float],
    pairs: Mapping[tuple[int, int], int | float],
    constant: int | float,
) -> tuple[int | float, ...]:
  if len(linear) != n + nsubs:
    raise ValueError("linear coefficient count is inconsistent")
  return (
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


def _primitive_integer_nullspace(
    rows: Sequence[Sequence[int]],
) -> tuple[tuple[int, ...], ...]:
  """Return a column basis for an exact integer nullspace.

  The input matrices in this module contain only Boolean quadratic features,
  and have at most a few dozen columns in the compact CRT applications.  A
  fraction-based RREF is consequently both fast and much safer than deriving
  a certificate from a floating numerical nullspace.
  """
  if not rows:
    raise ValueError("the nullspace matrix must contain at least one row")
  width = len(rows[0])
  if not width or any(len(row) != width for row in rows):
    raise ValueError("nullspace rows must have one nonzero common width")
  matrix = [[Fraction(int(value)) for value in row] for row in rows]
  pivot_columns: list[int] = []
  pivot_row = 0
  for column in range(width):
    selected = next(
      (row for row in range(pivot_row, len(matrix))
       if matrix[row][column]),
      None,
    )
    if selected is None:
      continue
    matrix[pivot_row], matrix[selected] = (
      matrix[selected], matrix[pivot_row]
    )
    pivot = matrix[pivot_row][column]
    matrix[pivot_row] = [value / pivot for value in matrix[pivot_row]]
    for row in range(len(matrix)):
      if row == pivot_row or not matrix[row][column]:
        continue
      multiplier = matrix[row][column]
      matrix[row] = [
        value - multiplier * pivot_value
        for value, pivot_value in zip(matrix[row], matrix[pivot_row])
      ]
    pivot_columns.append(column)
    pivot_row += 1
    if pivot_row == len(matrix):
      break

  free_columns = [
    column for column in range(width) if column not in pivot_columns
  ]
  basis: list[tuple[int, ...]] = []
  for free in free_columns:
    vector = [Fraction(0) for _ in range(width)]
    vector[free] = 1
    for row, pivot in enumerate(pivot_columns):
      vector[pivot] = -matrix[row][free]
    denominator = math.lcm(*(value.denominator for value in vector))
    integer = [int(value * denominator) for value in vector]
    divisor = math.gcd(*(abs(value) for value in integer))
    basis.append(tuple(value // divisor for value in integer))
  return tuple(basis)


def direct_codebook_modular_multiplication_qubo(
    problem: ExistentialModularMultiplicationProblem,
    codebook: Mapping[tuple[int, int], Sequence[int]],
    auxiliary_labels: Mapping[
      tuple[int, int], Sequence[int]
    ] | None = None,
    *,
    max_iterations: int = 100_000,
) -> ModularQuboEncoding:
  """Construct an exact integer QUBO from an exposed residue codebook.

  This routine performs no SAT, LP, MILP, or floating-point optimization.
  First it computes the exact nullspace of the selected zero-row moments.
  It then applies integer mistake corrections until every invalid lifted row
  has energy at least one and every valid row has nonnegative energy.

  ``codebook`` chooses one original-bit representative of every valid
  semantic residue pair.  ``auxiliary_labels`` optionally assigns the shared
  auxiliary bits on those selected witnesses.  Thus a discovered arithmetic
  codebook/lift rule can be turned directly into coefficients for any target
  without rerunning a coefficient solver.

  A returned ``unknown`` status means only that the bounded mistake process
  did not expose the chosen codebook.  It is not an impossibility proof.
  """
  if max_iterations < 1:
    raise ValueError("max_iterations must be positive")
  groups = problem.semantic_groups()
  normalized = {
    semantic: tuple(int(bit) for bit in original)
    for semantic, original in codebook.items()
  }
  if set(normalized) != set(groups):
    raise ValueError("codebook must contain every valid semantic pair")
  for semantic, original in normalized.items():
    if len(original) != problem.n or any(bit not in (0, 1)
                                         for bit in original):
      raise ValueError("codebook rows must be Boolean original-bit rows")
    if original not in groups[semantic]:
      raise ValueError(f"invalid codebook representative for {semantic}")

  if auxiliary_labels is None:
    labels = {semantic: () for semantic in groups}
  else:
    labels = {
      semantic: tuple(int(bit) for bit in label)
      for semantic, label in auxiliary_labels.items()
    }
    if set(labels) != set(groups):
      raise ValueError(
        "auxiliary labels must contain every valid semantic pair"
      )
  label_widths = {len(label) for label in labels.values()}
  if len(label_widths) != 1:
    raise ValueError("all auxiliary labels must have the same width")
  auxiliary_bits = next(iter(label_widths))
  if any(bit not in (0, 1) for label in labels.values() for bit in label):
    raise ValueError("auxiliary labels must be Boolean")

  selected = tuple(
    (normalized[semantic], labels[semantic]) for semantic in sorted(groups)
  )
  zero_features = tuple(
    _features(original, auxiliary) for original, auxiliary in selected
  )
  nullspace = _primitive_integer_nullspace(zero_features)
  if not nullspace:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=(),
      status="infeasible-codebook",
      message="selected zero moments have a trivial coefficient nullspace",
    )

  constraints: list[tuple[tuple[int, ...], int]] = []
  for original in itertools.product((0, 1), repeat=problem.n):
    threshold = 0 if problem.is_valid(original) else 1
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits):
      feature = _features(original, auxiliary)
      projected = tuple(
        sum(value * direction[index]
            for index, value in enumerate(feature))
        for direction in nullspace
      )
      if threshold and not any(projected):
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=(),
          status="infeasible-codebook",
          message=(
            "an invalid row has the same quadratic moments as the selected "
            "zero-row span"
          ),
        )
      constraints.append((projected, threshold))

  weights = [0 for _ in nullspace]
  iterations = 0
  while iterations < max_iterations:
    worst: tuple[int, tuple[int, ...], int] | None = None
    for projected, threshold in constraints:
      score = sum(value * weight
                  for value, weight in zip(projected, weights))
      deficit = threshold - score
      if deficit <= 0:
        continue
      if worst is None or deficit > worst[0]:
        worst = deficit, projected, score
    if worst is None:
      break
    deficit, projected, _score = worst
    norm = sum(value * value for value in projected)
    if not norm:
      return ModularQuboEncoding(
        n=problem.n,
        nsubs=auxiliary_bits,
        coefficients=(),
        status="infeasible-codebook",
        message="a required nonnegative row is fixed below zero",
      )
    step = max(1, (deficit + norm - 1) // norm)
    weights = [
      weight + step * value
      for weight, value in zip(weights, projected)
    ]
    iterations += 1
  else:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=(),
      status="unknown",
      message=(
        "exact codebook perceptron reached its iteration limit after "
        f"{max_iterations} corrections"
      ),
    )

  coefficients = tuple(
    sum(direction[index] * weight
        for direction, weight in zip(nullspace, weights))
    for index in range(len(zero_features[0]))
  )
  divisor = math.gcd(*(abs(value) for value in coefficients))
  if divisor > 1:
    coefficients = tuple(value // divisor for value in coefficients)
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, coefficients, auxiliary_bits
    )
  )
  if not verified:
    raise AssertionError(f"constructed an invalid exact QUBO: {message}")
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=auxiliary_bits,
    coefficients=coefficients,
    message=(
      "solver-free exact codebook construction; "
      f"{iterations} integer mistake corrections"
    ),
    zero_witnesses=witnesses,
  )


def direct_linear_congruence_qubo(
    input_weights: Sequence[int], modulus: int, target: int
) -> ModularQuboEncoding:
  """Construct ``(sum(weights*x) - target - modulus*q)**2`` exactly.

  The quotient uses a bounded covering basis.  Consequently the construction
  is an ideal QUBO for every nonnegative input-weight vector and needs
  ``ceil(log2(floor((sum(weights)-target)/modulus)+1))`` auxiliaries when the
  target is attainable above zero.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  if not input_weights or any(weight < 0 for weight in input_weights):
    raise ValueError("input weights must be a nonempty nonnegative sequence")
  target %= modulus
  maximum = sum(input_weights)
  quotient_maximum = max(0, (maximum - target) // modulus)
  quotient_basis = limited_integer_basis(quotient_maximum)
  combined = tuple(input_weights) + tuple(
    -modulus * weight for weight in quotient_basis
  )
  residual_constant = -target
  linear = [
    weight * weight + 2 * residual_constant * weight
    for weight in combined
  ]
  pairs = {
    (first, second): 2 * combined[first] * combined[second]
    for first in range(len(combined))
    for second in range(first + 1, len(combined))
  }
  coefficients = _assemble_coefficients(
    len(input_weights),
    len(quotient_basis),
    linear,
    pairs,
    residual_constant * residual_constant,
  )
  return ModularQuboEncoding(
    n=len(input_weights),
    nsubs=len(quotient_basis),
    coefficients=coefficients,
    message=(
      "direct quotient-square congruence; quotient basis="
      f"{quotient_basis}"
    ),
  )


def prime_power_hensel_radix(
    prime: int,
    exponent: int,
) -> tuple[int, ...]:
  """Return the canonical nonzero-symbol radix modulo ``prime**exponent``.

  Place ``i`` has one Boolean coordinate for each nonzero base-``prime``
  symbol.  Selecting symbol ``a`` contributes ``a * prime**i``.  Canonical
  words select at most one symbol per place; the direct construction below
  gives malformed multi-symbol places a positive penalty.
  """
  if not _is_prime(prime):
    raise ValueError("prime must be prime")
  if exponent < 1:
    raise ValueError("exponent must be positive")
  return prime_power_place_radix(
    prime,
    (tuple(range(1, prime)),) * exponent,
  )


def prime_power_place_radix(
    prime: int,
    digit_bases: Sequence[Sequence[int]],
) -> tuple[int, ...]:
  """Lift small base-``prime`` digit bases to a prime-power radix.

  ``digit_bases[i]`` encodes the digit at place ``prime**i``.  Every digit
  basis must have subset sums covering ``0..prime-1``; it may be redundant,
  and different places may use different widths.  The resulting radix is

  ``digit_bases[0] + prime*digit_bases[1] + ...``.

  This constructs and sharply parameterizes candidate affine radices.  It
  does not by itself assert that a requested modular relation has a quadratic
  separator on the radix; that remains a separate exact feasibility check.
  """
  if not _is_prime(prime):
    raise ValueError("prime must be prime")
  if not digit_bases:
    raise ValueError("at least one digit basis is required")

  lifted = []
  place_weight = 1
  required = set(range(prime))
  for place, raw_basis in enumerate(digit_bases):
    basis = tuple(sorted(map(int, raw_basis)))
    if not basis:
      raise ValueError(f"digit basis at place {place} is empty")
    if any(weight < 1 or weight >= prime for weight in basis):
      raise ValueError(
        f"digit basis at place {place} must use weights in 1..{prime - 1}"
      )
    reachable = {0}
    for weight in basis:
      reachable |= {value + weight for value in tuple(reachable)}
    if not required <= reachable:
      missing = min(required - reachable)
      raise ValueError(
        f"digit basis at place {place} does not represent digit {missing}"
      )
    lifted.extend(place_weight * weight for weight in basis)
    place_weight *= prime
  return tuple(lifted)


def _prime_power_canonical_word(
    value: int,
    prime: int,
    exponent: int,
) -> tuple[int, ...]:
  bits = []
  for _place in range(exponent):
    value, digit = divmod(value, prime)
    bits.extend(
      int(digit == symbol) for symbol in range(1, prime)
    )
  return tuple(bits)


def direct_prime_power_top_gcd_product_qubo(
    prime: int,
    exponent: int,
    target: int | None = None,
) -> tuple[
    ExistentialModularMultiplicationProblem,
    ModularQuboEncoding,
]:
  """Construct the top nonzero gcd class modulo ``prime**exponent``.

  The canonical target is ``prime**(exponent-1)``.  Lower-place products and
  malformed same-place symbol pairs receive coefficient two; compatible
  products on the target diagonal receive coefficient minus one.  With a
  constant of one this is nonnegative and vanishes exactly when the operand
  valuations add to ``exponent - 1`` and their leading symbols multiply to
  the requested top digit.  No auxiliary is required.
  """
  basis = prime_power_hensel_radix(prime, exponent)
  modulus = prime**exponent
  canonical_target = prime**(exponent - 1)
  if target is None:
    target = canonical_target
  target %= modulus
  if math.gcd(modulus, target) != canonical_target:
    raise ValueError(
      "target must be in the top nonzero prime-power gcd class"
    )
  target_unit = target // canonical_target
  right_basis = tuple(
    target_unit * weight % modulus for weight in basis
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, basis, right_basis
  )

  digit_width = prime - 1
  operand_width = len(basis)
  total_bits = 2 * operand_width
  digit_groups = tuple(
    tuple(
      place * digit_width + symbol - 1
      for symbol in range(1, prime)
    )
    for place in range(exponent)
  )
  pairs: dict[tuple[int, int], int] = {}

  for offset in (0, operand_width):
    for group in digit_groups:
      for first, second in itertools.combinations(group, 2):
        pairs[offset + first, offset + second] = 2

  for left_place in range(exponent):
    for right_place in range(exponent):
      for left_symbol in range(1, prime):
        for right_symbol in range(1, prime):
          pair = (
            digit_groups[left_place][left_symbol - 1],
            operand_width
            + digit_groups[right_place][right_symbol - 1],
          )
          if left_place + right_place < exponent - 1:
            pairs[pair] = pairs.get(pair, 0) + 2
          elif (
              left_place + right_place == exponent - 1
              and left_symbol * right_symbol % prime == 1
          ):
            pairs[pair] = pairs.get(pair, 0) - 1

  coefficients = _assemble_coefficients(
    total_bits, 0, (0,) * total_bits, pairs, 1
  )
  witnesses = []
  for left in range(1, modulus):
    reduced = left
    valuation = 0
    while reduced % prime == 0:
      reduced //= prime
      valuation += 1
    right_valuation = exponent - 1 - valuation
    if right_valuation < 0:
      continue
    leading = pow(reduced % prime, -1, prime)
    for upper in range(prime**valuation):
      canonical_right = (
        prime**right_valuation * (leading + prime * upper)
      )
      original = (
        _prime_power_canonical_word(left, prime, exponent)
        + _prime_power_canonical_word(
          canonical_right, prime, exponent
        )
      )
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError("prime-power witness retargeting failed")
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError("prime-power witness has nonzero energy")
      witnesses.append((semantic, original, ()))

  encoding = ModularQuboEncoding(
    n=total_bits,
    nsubs=0,
    coefficients=coefficients,
    message="verified algebraically",
    zero_witnesses=tuple(witnesses),
  )
  if total_bits <= 20:
    verified, message, exhaustive = (
      verify_existential_modular_multiplication_qubo(
        problem, coefficients, 0
      )
    )
    if not verified:
      raise AssertionError(message)
    encoding = ModularQuboEncoding(
      n=total_bits,
      nsubs=0,
      coefficients=coefficients,
      message=message,
      zero_witnesses=exhaustive,
    )
  return problem, encoding


def direct_prime_mobius_inverse_product_qubo(
    modulus: int,
    target: int = 1,
    *,
    free_width: int | None = None,
) -> tuple[
    ExistentialModularMultiplicationProblem,
    ModularQuboEncoding,
]:
  """Construct an affine-radix prime unit product without a solver.

  A gap-free Boolean cube represents only ``1..modulus-1`` on its fixed-one
  face.  Modular inversion on that cube has an exact Boolean-lattice Möbius
  expansion.  Every nonzero monomial coefficient becomes a genuine
  right-radix weight, while direct nonnegative AND penalties enforce a
  downward monomial chain.  Bases needing a zero-weight intermediate are
  skipped, so this introduces neither pseudo-radix bits nor auxiliaries.

  The construction is intended as a proved upper bound.  It prioritizes
  guaranteed discovery; a later narrower certificate replaces it under the
  cache's variable-first ordering.
  """
  if not _is_prime(modulus) or modulus == 2:
    raise ValueError("modulus must be an odd prime")
  target %= modulus
  if target == 0:
    raise ValueError("target must be nonzero modulo the prime")
  if free_width is None:
    free_width = math.ceil(math.log2(modulus - 1))
  if free_width < 1 or (1 << free_width) < modulus - 1:
    raise ValueError("free_width is too small to cover the nonzero residues")

  chosen = None
  size = 1 << free_width
  for directions in gap_free_subset_sum_bases(
      modulus - 2, free_width
  ):
    inverse_values = [
      target * pow(
        1 + sum(
          directions[bit]
          for bit in range(free_width) if mask & (1 << bit)
        ),
        -1,
        modulus,
      ) % modulus
      for mask in range(size)
    ]
    mobius = list(inverse_values)
    for bit in range(free_width):
      coordinate = 1 << bit
      for mask in range(size):
        if mask & coordinate:
          mobius[mask] = (
            mobius[mask] - mobius[mask ^ coordinate]
          ) % modulus
    support = {
      mask for mask, coefficient in enumerate(mobius)
      if coefficient
    }
    if 0 not in support:
      continue

    parents: dict[int, tuple[int, int]] = {}
    constructible = {
      0, *(1 << bit for bit in range(free_width))
    }
    for mask in sorted(support, key=lambda item: (item.bit_count(), item)):
      if mask.bit_count() < 2:
        continue
      parent_choice = next((
        (mask ^ (1 << bit), bit)
        for bit in range(free_width)
        if (
          mask & (1 << bit)
          and (mask ^ (1 << bit)) in constructible
        )
      ), None)
      if parent_choice is None:
        break
      parents[mask] = parent_choice
      constructible.add(mask)
    else:
      chosen = (
        tuple(directions),
        tuple(mobius),
        tuple(sorted(
          support, key=lambda item: (item.bit_count(), item)
        )),
        parents,
        tuple(inverse_values),
      )
      break
  if chosen is None:
    raise ValueError(
      "no downward-constructible nonzero Möbius radix was found"
    )

  directions, mobius, support, parents, inverse_values = chosen
  left_basis = (1, *directions)
  right_basis = tuple(mobius[mask] for mask in support)
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )
  left_width = len(left_basis)
  right_index = {
    mask: left_width + index for index, mask in enumerate(support)
  }
  total = left_width + len(right_basis)
  linear = [0] * total
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def add_fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def add_copy(first: int, second: int) -> None:
    add_linear(first, 1)
    add_linear(second, 1)
    add_pair(first, second, -2)

  def add_and(first: int, second: int, product: int) -> None:
    add_pair(first, second, 1)
    add_pair(first, product, -2)
    add_pair(second, product, -2)
    add_linear(product, 3)

  add_fixed_one(0)
  for mask in support:
    output = right_index[mask]
    degree = mask.bit_count()
    if degree == 0:
      add_fixed_one(output)
    elif degree == 1:
      add_copy(1 + (mask.bit_length() - 1), output)
    else:
      parent, new_bit = parents[mask]
      parent_variable = (
        1 + (parent.bit_length() - 1)
        if parent.bit_count() == 1
        else right_index[parent]
      )
      add_and(parent_variable, 1 + new_bit, output)

  coefficients = _assemble_coefficients(
    total, 0, linear, pairs, constant
  )
  witnesses = []
  covered = set()
  for raw in range(size):
    free_bits = tuple(
      (raw >> bit) & 1 for bit in range(free_width)
    )
    left_word = (1, *free_bits)
    right_word = tuple(
      int((raw & mask) == mask) for mask in support
    )
    original = left_word + right_word
    semantic = problem.residues(original)
    if semantic[1] != inverse_values[raw]:
      raise AssertionError("Möbius radix decoded the wrong inverse")
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("Möbius radix product is incorrect")
    if qubo_energy(coefficients, original, ()) != 0:
      raise AssertionError("Möbius graph witness has nonzero energy")
    covered.add(semantic)
    witnesses.append((semantic, original, ()))
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(1, modulus)
  }
  if covered != expected:
    raise AssertionError("Möbius radix misses prime unit pairs")

  # The global proof is a sum of fixed-bit, copy, and Rosenberg penalties.
  # Make the only nontrivial local truth table executable.
  if any(
      (
        x * y - 2 * x * z - 2 * y * z + 3 * z < 0
        or (
          x * y - 2 * x * z - 2 * y * z + 3 * z == 0
        ) != (z == x * y)
      )
      for x, y, z in itertools.product((0, 1), repeat=3)
  ):
    raise AssertionError("invalid Rosenberg AND penalty")

  return problem, ModularQuboEncoding(
    n=total,
    nsubs=0,
    coefficients=coefficients,
    message=(
      "verified algebraically; affine inverse Möbius radix "
      f"with {len(support)} monomial coordinates"
    ),
    zero_witnesses=tuple(witnesses),
  )


def direct_power_of_two_unit_product_qubo(
    exponent: int,
    target: int = 1,
    *,
    _legacy_two_gate_lift: bool = False,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Generate ``X*Y == target (mod 2**exponent)`` without a solver.

  For exponents two through six, inversion on the odd residues is affine in
  the free binary digits.  Exact finite differences recover its modular
  coefficients.  Exhaustive sign selection (at most 32 choices) converts
  those coefficients into a covering right radix whose bits are copies or
  complements of the free left bits.  The QUBO is consequently a sum of
  fixed-bit and equality/complement penalties.

  Modulo 128, inversion has one additional top-bit term

  ``64 * (a*b xor a*c xor b*c)``.

  A duplicated weight-64 left digit absorbs that term.  Its Boolean value is
  the majority of ``a,b,c`` and is enforced by the nonnegative quadratic

  ``a*b + a*c + b*c - 2*z*(a+b+c) + 3*z``.

  A legacy modulo-256 construction used a second correction bit

  ``(a xor b) * (c xor d)``.

  With ``p=a*b`` and ``q=c*d``, both XORs are affine integer expressions,
  ``u=a+b-2*p`` and ``v=c+d-2*q``.  Two Rosenberg AND penalties for ``p,q``
  plus one for ``z=u*v`` give a direct two-auxiliary construction.  The two
  correction bits are genuine duplicated weight-64 and weight-128 radix
  coordinates.  It is retained as an internal regression control.  The
  default construction instead applies the inverse-polynomial majority
  substitution below: at exponent eight, two majority radix coordinates
  absorb every nonlinear term, giving 18 radix variables and no auxiliaries.

  For exponents eight through forty, a systematic inverse-polynomial
  construction avoids conventional auxiliaries.  Modular Möbius
  differences expand inversion as a multilinear polynomial in the free bits.
  Exact majority substitutions first combine compatible groups of three
  quadratic terms and one cubic term into a single nonlinear radix digit.
  Through exponent twelve, the optimized construction uses direct majority
  and AND penalties.  For exponents thirteen through forty, every nonzero
  coefficient becomes a left radix weight and its monomial becomes the
  corresponding Boolean coordinate.  The exact support is
  downward-connected: every nonlinear monomial has a supported
  degree-one-smaller parent.  A shared Rosenberg AND DAG therefore exposes
  the complete polynomial with no conventional auxiliaries and coefficients
  bounded by three.

  The returned residue bases cover every residue and the default construction
  is auxiliary-free at every supported exponent.  ``target`` must be odd;
  multiplying the right radix by it retargets the target-one construction.
  """
  if exponent < 2 or exponent > 40:
    raise ValueError(
      "the direct construction currently supports 2 <= exponent <= 40"
    )
  modulus = 1 << exponent
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be a unit (odd) modulo the power of two")
  if _legacy_two_gate_lift and exponent != 8:
    raise ValueError("the legacy two-gate lift exists only at exponent eight")

  linear: list[int] = []
  pairs: dict[tuple[int, int], int] = {}
  constant = 0
  state_block_r11 = False
  signed_majority_r12 = False

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def add_fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def add_copy(left: int, right: int, complement: bool) -> None:
    nonlocal constant
    if complement:
      # (left + right - 1)^2 on Boolean variables.
      constant += 1
      add_linear(left, -1)
      add_linear(right, -1)
      add_pair(left, right, 2)
    else:
      # (left - right)^2 on Boolean variables.
      add_linear(left, 1)
      add_linear(right, 1)
      add_pair(left, right, -2)

  def add_product(
      left: Mapping[int, int],
      right: Mapping[int, int],
      scale: int = 1,
  ) -> None:
    """Add a scaled product of two affine forms without constants."""
    for first, first_weight in left.items():
      for second, second_weight in right.items():
        value = scale * first_weight * second_weight
        if first == second:
          add_linear(first, value)
        else:
          add_pair(first, second, value)

  def add_and_penalty(
      first: int, second: int, product: int, scale: int = 1
  ) -> None:
    add_pair(first, second, scale)
    add_pair(first, product, -2 * scale)
    add_pair(second, product, -2 * scale)
    add_linear(product, 3 * scale)

  def add_local_quadratic(
      variables: Sequence[int],
      energy: Callable[[tuple[int, ...]], int],
  ) -> None:
    """Expand a small local quadratic truth table into the global QUBO."""
    nonlocal constant
    values = [
      energy(tuple((mask >> bit) & 1 for bit in range(len(variables))))
      for mask in range(1 << len(variables))
    ]
    for bit in range(len(variables)):
      coordinate = 1 << bit
      for mask in range(1 << len(variables)):
        if mask & coordinate:
          values[mask] -= values[mask ^ coordinate]
    for mask, value in enumerate(values):
      if not value:
        continue
      degree = mask.bit_count()
      if degree == 0:
        constant += value
      elif degree == 1:
        add_linear(variables[mask.bit_length() - 1], value)
      elif degree == 2:
        local = tuple(
          bit for bit in range(len(variables)) if mask & (1 << bit)
        )
        add_pair(variables[local[0]], variables[local[1]], value)
      else:
        raise AssertionError("local gate penalty is not quadratic")

  if exponent <= 6:
    left_basis = tuple(1 << index for index in range(exponent))
    free_count = exponent - 1
    inverse_values = tuple(
      pow(
        1 + sum(
          ((mask >> index) & 1) << (index + 1)
          for index in range(free_count)
        ),
        -1,
        modulus,
      )
      for mask in range(1 << free_count)
    )
    affine_constant = inverse_values[0]
    affine = tuple(
      (inverse_values[1 << index] - affine_constant) % modulus
      for index in range(free_count)
    )
    if any(
        inverse_values[mask] != (
          affine_constant + sum(
            affine[index]
            for index in range(free_count) if (mask >> index) & 1
          )
        ) % modulus
        for mask in range(1 << free_count)
    ):
      raise AssertionError(
        "power-of-two inverse unexpectedly ceased to be affine"
      )

    candidates = []
    for complement_mask in range(1 << free_count):
      variable_weights = tuple(
        ((-coefficient) if (complement_mask >> index) & 1
         else coefficient) % modulus
        for index, coefficient in enumerate(affine)
      )
      if any(weight == 0 for weight in variable_weights):
        continue
      complement_constant = sum(
        variable_weights[index]
        for index in range(free_count)
        if (complement_mask >> index) & 1
      )
      fixed_weight = (affine_constant - complement_constant) % modulus
      if fixed_weight == 0:
        continue
      basis = variable_weights + (fixed_weight,)
      represented = {
        _subset_sum(bits, basis) % modulus
        for bits in itertools.product((0, 1), repeat=exponent)
      }
      if len(represented) == modulus:
        candidates.append((
          max(basis), sum(basis), basis, complement_mask
        ))
    if not candidates:
      raise AssertionError("no covering signed affine inverse radix exists")
    _maximum, _sum, right_basis, complement_mask = min(candidates)
    right_basis = tuple((target * weight) % modulus
                        for weight in right_basis)

    original_count = 2 * exponent
    linear = [0] * original_count
    add_fixed_one(0)
    for index in range(free_count):
      add_copy(
        index + 1,
        exponent + index,
        bool((complement_mask >> index) & 1),
      )
    add_fixed_one(original_count - 1)
  elif exponent == 7:
    # Free left coordinates are a,b,c,d,e,u.  The duplicated top-weight
    # coordinates u,z represent the ordinary top bit as u xor z.
    left_basis = (1, 2, 4, 8, 16, 32, 64, 64)
    right_basis_for_one = (42, 52, 56, 16, 32, 64, 29)
    right_basis = tuple(
      (target * weight) % modulus for weight in right_basis_for_one
    )
    original_count = len(left_basis) + len(right_basis)
    linear = [0] * original_count
    add_fixed_one(0)

    left_free = (1, 2, 3, 4, 5, 6)
    right_offset = len(left_basis)
    complement_mask = 0b011010  # b,d,e are complemented.
    for index, left_index in enumerate(left_free):
      add_copy(
        left_index,
        right_offset + index,
        bool((complement_mask >> index) & 1),
      )
    add_fixed_one(original_count - 1)

    # z = majority(a,b,c), where z is left coordinate seven.
    a, b, c, z = 1, 2, 3, 7
    add_pair(a, b, 1)
    add_pair(a, c, 1)
    add_pair(b, c, 1)
    add_pair(a, z, -2)
    add_pair(b, z, -2)
    add_pair(c, z, -2)
    add_linear(z, 3)

  elif exponent == 8 and _legacy_two_gate_lift:
    # The left correction coordinates z0,z1 have weights 64 and 128.  For
    # free coordinates a..g, adding these correction digits makes modular
    # inversion affine with coefficients
    # (170,204,56,240,224,192,128).  Complement mask 59 turns the affine
    # coefficients and constant into a compact covering right radix.
    left_basis = (1, 2, 4, 8, 16, 32, 64, 128, 64, 128)
    right_basis_for_one = (86, 52, 56, 16, 32, 64, 128, 7)
    right_basis = tuple(
      (target * weight) % modulus for weight in right_basis_for_one
    )
    original_count = len(left_basis) + len(right_basis)
    auxiliary_count = 2
    linear = [0] * (original_count + auxiliary_count)
    add_fixed_one(0)

    right_offset = len(left_basis)
    complement_mask = 0b0111011
    for index, left_index in enumerate(range(1, 8)):
      add_copy(
        left_index,
        right_offset + index,
        bool((complement_mask >> index) & 1),
      )
    add_fixed_one(original_count - 1)

    a, b, c, d = 1, 2, 3, 4
    z0, z1 = 8, 9
    p, q = original_count, original_count + 1

    # z0 = majority(a,b,c).
    add_pair(a, b, 1)
    add_pair(a, c, 1)
    add_pair(b, c, 1)
    add_pair(a, z0, -2)
    add_pair(b, z0, -2)
    add_pair(c, z0, -2)
    add_linear(z0, 3)

    # Twice the two AND penalties makes every off-graph assignment dominate
    # the substituted final Rosenberg term below.
    for first, second, product in ((a, b, p), (c, d, q)):
      add_and_penalty(first, second, product, 2)

    # z1 = u*v, where u=a xor b and v=c xor d once p=ab and q=cd.
    u = {a: 1, b: 1, p: -2}
    v = {c: 1, d: 1, q: -2}
    add_product(u, v)
    add_product(u, {z1: 1}, -2)
    add_product(v, {z1: 1}, -2)
    add_linear(z1, 3)

  elif exponent == 11:
    # The standard-binary inverse Mobius polynomial has ten remaining
    # quadratic/cubic terms after its six majority substitutions.  All ten
    # depend only on the four least-significant free input bits and their
    # weighted sum takes just eight values modulo 2048.  The four radix
    # coordinates below encode that complete residual state; one exact
    # eight-variable quadratic tile exposes their graph.  Thus four state
    # digits replace ten monomial digits, with no conventional auxiliaries.
    singleton_weights = (
      682, 1228, 1592, 240, 992,
      1984, 1920, 1792, 1536, 1024,
    )
    majorities = (
      ((0, 2, 4), 512),
      ((0, 1, 6), 1024),
      ((0, 1, 5), 1536),
      ((0, 2, 5), 1024),
      ((0, 1, 4), 1792),
      ((1, 3, 4), 1024),
    )
    state_weights = (64, 256, 960, 1344)
    left_basis = (
      1,
      *singleton_weights,
      *(weight for _bits, weight in majorities),
      *state_weights,
    )
    inverse_directions = tuple(1 << bit for bit in range(1, exponent))
    right_basis = tuple(
      target * weight % modulus for weight in (1, *inverse_directions)
    )
    original_count = len(left_basis) + len(right_basis)
    linear = [0] * original_count
    add_fixed_one(0)
    right_offset = len(left_basis)
    add_fixed_one(right_offset)
    for bit in range(exponent - 1):
      add_copy(1 + bit, right_offset + 1 + bit, False)

    majority_offset = 1 + len(singleton_weights)
    for number, (bits, _weight) in enumerate(majorities):
      inputs = tuple(right_offset + 1 + bit for bit in bits)
      output = majority_offset + number
      first, second, third = inputs
      add_pair(first, second, 1)
      add_pair(first, third, 1)
      add_pair(second, third, 1)
      add_pair(first, output, -2)
      add_pair(second, output, -2)
      add_pair(third, output, -2)
      add_linear(output, 3)

    # Variable order is the four low input bits followed by the four state
    # digits of weights (64, 256, 960, 1344).  Coefficients are stored as
    # eight linears, 28 lexicographic pairs, then the constant.
    state_tile = (
      0, 0, 0, 0, 3, 2, 3, 3,
      1, 1, 2, 0, -1, -1, -2,
      1, 2, -1, 1, -2, -2, 1,
      1, -1, -2, -1, -2, -1, 0,
      -2, -1, -2, -1, -1, 0, 2,
      0,
    )
    state_offset = majority_offset + len(majorities)
    tile_variables = (
      *(right_offset + 1 + bit for bit in range(4)),
      *(state_offset + bit for bit in range(4)),
    )
    for local, value in enumerate(state_tile[:8]):
      add_linear(tile_variables[local], value)
    position = 8
    for first in range(8):
      for second in range(first + 1, 8):
        add_pair(
          tile_variables[first], tile_variables[second],
          state_tile[position],
        )
        position += 1
    constant += state_tile[position]
    state_block_r11 = True

  elif exponent == 12:
    # Sparse modular regression over every signed three-input majority found
    # this exact 14-gate inverse chart.  Each output is a genuine radix digit
    # with a direct quadratic graph.  It cuts the previous 31-coordinate
    # inverse side to 26 coordinates; the complete leaf drops from 43 to 38
    # variables.  The certificate was checked on all 2048 odd residues.
    affine_weights = (
      3818, 716, 3064, 112, 736, 1472,
      3968, 1792, 3584, 3072, 2048,
    )
    signed_majorities = (
      ((0, 1, 2), (0, 1, 0), 1600),
      ((0, 1, 3), (0, 1, 0), 3200),
      ((0, 1, 4), (0, 1, 0), 2304),
      ((0, 1, 5), (0, 1, 0), 2560),
      ((0, 1, 6), (0, 0, 1), 3072),
      ((0, 1, 7), (0, 1, 1), 2048),
      ((0, 2, 3), (0, 0, 0), 1792),
      ((0, 2, 4), (0, 0, 1), 2560),
      ((0, 2, 5), (0, 0, 0), 3072),
      ((0, 3, 4), (0, 1, 1), 1024),
      ((1, 2, 3), (0, 0, 1), 512),
      ((1, 2, 4), (0, 1, 0), 3072),
      ((1, 2, 6), (0, 0, 1), 2048),
      ((2, 3, 5), (0, 0, 1), 2048),
    )
    left_basis = (
      1025,
      *affine_weights,
      *(weight for _inputs, _complements, weight in signed_majorities),
    )
    right_basis = tuple(
      target * (1 << bit) % modulus for bit in range(exponent)
    )
    original_count = len(left_basis) + len(right_basis)
    linear = [0] * original_count
    add_fixed_one(0)
    right_offset = len(left_basis)
    add_fixed_one(right_offset)
    for bit in range(exponent - 1):
      add_copy(1 + bit, right_offset + 1 + bit, False)

    gate_offset = 1 + len(affine_weights)
    for number, (inputs, complements, _weight) in enumerate(
        signed_majorities
    ):
      variables = tuple(
        right_offset + 1 + bit for bit in inputs
      ) + (gate_offset + number,)

      def signed_majority_penalty(
          values: tuple[int, ...],
          complements: tuple[int, int, int] = complements,
      ) -> int:
        first, second, third = tuple(
          value ^ complement
          for value, complement in zip(values[:3], complements)
        )
        output = values[3]
        return (
          first * second + first * third + second * third
          - 2 * output * (first + second + third)
          + 3 * output
        )

      add_local_quadratic(variables, signed_majority_penalty)
    signed_majority_r12 = True

  elif exponent <= 12:
    # Exact modular Möbius transform of x -> x^-1 on odd binary words.
    free_count = exponent - 1
    inverse_directions = tuple(
      1 << (bit + 1) for bit in range(free_count)
    )
    if exponent == 12:
      # Exact finite-domain optimization of the odd multipliers in
      # d_i = 2**i * u_i.  The distinct 2-adic valuations still make this a
      # bijective coordinate system on the odd residues, while the inverse
      # polynomial admits eight majority substitutions and only 31 left
      # radix coordinates instead of the binary radix's 35.
      inverse_directions = (
        2242, 2188, 8, 848, 1312, 2752,
        3200, 2816, 2560, 1024, 2048,
      )
    inverse_mobius = [
      pow(
        (1 + sum(
          inverse_directions[bit]
          for bit in range(free_count) if mask & (1 << bit)
        )) % modulus,
        -1,
        modulus,
      )
      for mask in range(1 << free_count)
    ]
    for bit in range(free_count):
      coordinate = 1 << bit
      for mask in range(1 << free_count):
        if mask & coordinate:
          inverse_mobius[mask] = (
            inverse_mobius[mask]
            - inverse_mobius[mask ^ coordinate]
          ) % modulus
    monomial_masks = tuple(
      mask for mask, coefficient in enumerate(inverse_mobius)
      if coefficient
    )
    if max(mask.bit_count() for mask in monomial_masks) > 3:
      raise AssertionError(
        "inverse polynomial exceeded the direct cubic construction"
      )
    # Replace
    #
    #   w*(a*b + a*c + b*c - 2*a*b*c)
    #
    # by one weight-w majority coordinate whenever doing so strictly reduces
    # the number of radix digits.  This is exact arithmetic modulo 2**r, not
    # a Boolean/LP heuristic.  The majority graph has a direct nonnegative
    # quadratic penalty, so every accepted substitution saves actual QUBO
    # variables as well as polynomial terms.
    residual = {
      mask: inverse_mobius[mask] for mask in monomial_masks
    }
    majorities: list[tuple[tuple[int, int, int], int]] = []
    used_majorities: set[tuple[int, int, int]] = set()

    def majority_residual_factorable(
        candidate: Mapping[int, int]
    ) -> bool:
      masks = set(candidate)
      for mask in masks:
        if mask.bit_count() != 3:
          continue
        bits = tuple(
          1 << bit for bit in range(free_count)
          if mask & (1 << bit)
        )
        if not any(
            first | second in masks
            for first, second in itertools.combinations(bits, 2)
        ):
          return False
      return True

    while True:
      best: tuple[
        int, tuple[int, int, int], int, dict[int, int]
      ] | None = None
      for bit_indices in itertools.combinations(range(free_count), 3):
        bits = tuple(1 << bit for bit in bit_indices)
        if bits in used_majorities:
          continue
        pair_masks = tuple(
          first | second
          for first, second in itertools.combinations(bits, 2)
        )
        triple_mask = bits[0] | bits[1] | bits[2]
        weights = {
          residual.get(pair, 0) for pair in pair_masks
        }
        triple = residual.get(triple_mask, 0)
        if triple % 2 == 0:
          half = (-triple // 2) % (modulus // 2)
          weights.update((half, half + modulus // 2))
        for weight in sorted(weights - {0}):
          candidate = dict(residual)
          for mask, coefficient in (
              *((pair, 1) for pair in pair_masks),
              (triple_mask, -2),
          ):
            value = (candidate.get(mask, 0) - weight * coefficient) % modulus
            if value:
              candidate[mask] = value
            else:
              candidate.pop(mask, None)
          saving = len(residual) - len(candidate) - 1
          if saving <= 0 or not majority_residual_factorable(candidate):
            continue
          choice = (saving, bits, weight, candidate)
          if best is None or choice[:3] > best[:3]:
            best = choice
      if best is None:
        break
      _saving, bits, weight, residual = best
      majorities.append((bits, weight))
      used_majorities.add(bits)

    monomial_masks = tuple(sorted(residual))
    monomial_index = {
      mask: index for index, mask in enumerate(monomial_masks)
    }
    majority_offset = len(monomial_masks)
    left_basis = (
      *(residual[mask] for mask in monomial_masks),
      *(weight for _bits, weight in majorities),
    )
    right_basis = tuple(
      (target * weight) % modulus
      for weight in (1, *inverse_directions)
    )
    original_count = len(left_basis) + len(right_basis)
    linear = [0] * original_count
    add_fixed_one(monomial_index[0])

    right_offset = len(left_basis)
    add_fixed_one(right_offset)
    for bit in range(free_count):
      add_copy(
        monomial_index[1 << bit], right_offset + bit + 1, False
      )
    for mask in monomial_masks:
      degree = mask.bit_count()
      if degree == 2:
        bits = tuple(1 << bit for bit in range(free_count)
                     if mask & (1 << bit))
        add_and_penalty(
          monomial_index[bits[0]],
          monomial_index[bits[1]],
          monomial_index[mask],
        )
      elif degree == 3:
        bits = tuple(1 << bit for bit in range(free_count)
                     if mask & (1 << bit))
        pair = next((
          first | second
          for first, second in itertools.combinations(bits, 2)
          if first | second in monomial_index
        ), None)
        if pair is None:
          raise AssertionError(
            "cubic inverse term has no reusable quadratic coordinate"
          )
        remaining = next(bit for bit in bits if not pair & bit)
        add_and_penalty(
          monomial_index[pair],
          monomial_index[remaining],
          monomial_index[mask],
        )
    for majority_number, (bits, _weight) in enumerate(majorities):
      inputs = tuple(
        right_offset + bit.bit_length()
        for bit in bits
      )
      output = majority_offset + majority_number
      first, second, third = inputs
      add_pair(first, second, 1)
      add_pair(first, third, 1)
      add_pair(second, third, 1)
      add_pair(first, output, -2)
      add_pair(second, output, -2)
      add_pair(third, output, -2)
      add_linear(output, 3)

  else:
    # The standard-binary inverse polynomial remains sparse and
    # downward-connected through exponent forty.  A monomial can only survive
    # modulo 2**r when the sum of its bit-direction valuations is below r.
    # Enumerating just those distinct-part partitions avoids the former dense
    # 2**(r - 1)-entry truth table.  Each supported monomial is a genuine left
    # radix coordinate.  A supported parent of degree one less exposes it with
    # one Rosenberg AND penalty, and processing masks by degree makes the graph
    # acyclic.
    free_count = exponent - 1
    inverse_directions = tuple(
      1 << (bit + 1) for bit in range(free_count)
    )
    candidates: list[int] = []

    def add_candidates(
        next_weight: int, valuation: int, mask: int
    ) -> None:
      candidates.append(mask)
      for weight in range(next_weight, exponent - valuation):
        add_candidates(
          weight + 1,
          valuation + weight,
          mask | (1 << (weight - 1)),
        )

    add_candidates(1, 0, 0)
    inverse_values = {
      mask: pow(1 + 2 * mask, -1, modulus)
      for mask in candidates
    }
    inverse_mobius: dict[int, int] = {}
    for mask in candidates:
      degree = mask.bit_count()
      coefficient = 0
      subset = mask
      while True:
        value = inverse_values[subset]
        coefficient += (
          -value
          if (degree - subset.bit_count()) & 1
          else value
        )
        if subset == 0:
          break
        subset = (subset - 1) & mask
      coefficient %= modulus
      if coefficient:
        inverse_mobius[mask] = coefficient
    monomial_masks = tuple(sorted(inverse_mobius))
    monomial_index = {
      mask: index for index, mask in enumerate(monomial_masks)
    }
    left_basis = tuple(
      inverse_mobius[mask] for mask in monomial_masks
    )
    # The constant coordinate has weight one.  The singleton coordinates
    # retain valuations 1, 2, ..., exponent - 1 under finite differences,
    # so those coordinates alone form a complete mixed-radix cover of
    # Z/(2**exponent).  Nonlinear coordinates only add redundancy.
    if left_basis[monomial_index[0]] != 1:
      raise AssertionError("inverse constant coordinate is not one")
    for bit in range(free_count):
      weight = left_basis[monomial_index[1 << bit]]
      if (weight & -weight).bit_length() - 1 != bit + 1:
        raise AssertionError(
          "inverse singleton coordinates do not prove residue coverage"
        )
    del inverse_values, inverse_mobius
    right_basis = tuple(
      target * weight % modulus
      for weight in (1, *inverse_directions)
    )
    original_count = len(left_basis) + len(right_basis)
    linear = [0] * original_count
    add_fixed_one(monomial_index[0])
    right_offset = len(left_basis)
    add_fixed_one(right_offset)
    for bit in range(free_count):
      add_copy(
        monomial_index[1 << bit], right_offset + bit + 1, False
      )
    for mask in sorted(
        monomial_masks, key=lambda item: (item.bit_count(), item)
    ):
      if mask.bit_count() < 2:
        continue
      parent_and_bit = next((
        (mask ^ (1 << bit), 1 << bit)
        for bit in range(free_count)
        if (
          mask & (1 << bit)
          and mask ^ (1 << bit) in monomial_index
        )
      ), None)
      if parent_and_bit is None:
        raise AssertionError(
          "inverse Möbius support is not downward-connected"
        )
      parent, remaining = parent_and_bit
      add_and_penalty(
        monomial_index[parent],
        monomial_index[remaining],
        monomial_index[mask],
      )
    majorities = []

  problem = ExistentialModularMultiplicationProblem(
    modulus,
    target,
    left_basis,
    right_basis,
    _coverage_proved=exponent > 12,
  )
  auxiliary_bits = 2 if _legacy_two_gate_lift else 0
  coefficients = _assemble_coefficients(
    problem.n, auxiliary_bits, linear, pairs, constant
  )
  if exponent < 8:
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, coefficients, auxiliary_bits
      )
    )
    if not verified:
      raise AssertionError(f"constructed an invalid direct QUBO: {message}")
  elif exponent == 8 and _legacy_two_gate_lift:
    # Algebraic verification avoids making the direct generator enumerate
    # all 2**20 lifted assignments.  Each summand is nonnegative and its zero
    # set is checked below.  Their common zeros are then enumerated over the
    # seven genuinely free coordinates, proving exact semantic coverage.
    def and_penalty(x: int, y: int, product: int) -> int:
      return x * y - 2 * x * product - 2 * y * product + 3 * product

    for a, b, c, z0 in itertools.product((0, 1), repeat=4):
      majority = (
        a * b + a * c + b * c
        - 2 * z0 * (a + b + c) + 3 * z0
      )
      expected = int(a + b + c >= 2)
      if majority < 0 or (majority == 0) != (z0 == expected):
        raise AssertionError("invalid majority radix-lift penalty")
    for a, b, c, d, z1, p, q in itertools.product((0, 1), repeat=7):
      u = a + b - 2 * p
      v = c + d - 2 * q
      gate = (
        2 * (and_penalty(a, b, p) + and_penalty(c, d, q))
        + u * v - 2 * u * z1 - 2 * v * z1 + 3 * z1
      )
      expected = (
        p == a * b
        and q == c * d
        and z1 == ((a ^ b) & (c ^ d))
      )
      if gate < 0 or (gate == 0) != expected:
        raise AssertionError("invalid modulus-256 correction gate")

    witness_list = []
    semantics = set()
    for mask in range(1 << 7):
      free = tuple((mask >> index) & 1 for index in range(7))
      a, b, c, d = free[:4]
      z0 = int(a + b + c >= 2)
      z1 = (a ^ b) & (c ^ d)
      p, q = a * b, c * d
      left = (1, *free, z0, z1)
      right_free = tuple(
        1 - bit if (complement_mask >> index) & 1 else bit
        for index, bit in enumerate(free)
      )
      right = (*right_free, 1)
      original = left + right
      auxiliary = (p, q)
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError("invalid modulus-256 semantic witness")
      if qubo_energy(coefficients, original, auxiliary) != 0:
        raise AssertionError("modulus-256 witness has nonzero energy")
      semantics.add(semantic)
      witness_list.append((semantic, original, auxiliary))
    if semantics != set(problem.semantic_groups()):
      raise AssertionError("modulus-256 witnesses do not cover every unit")
    witnesses = tuple(witness_list)
  elif state_block_r11:
    residual_coefficients = {
      0b0011: 1344,
      0b0101: 1216,
      0b0110: 960,
      0b0111: 1152,
      0b1001: 1664,
      0b1010: 1408,
      0b1011: 256,
      0b1100: 1280,
      0b1101: 512,
      0b1110: 1024,
    }
    state_words = {
      0: (0, 0, 0, 0),
      9: (1, 1, 1, 1),
      15: (0, 0, 1, 0),
      19: (0, 1, 1, 0),
      20: (1, 1, 1, 0),
      21: (0, 0, 0, 1),
      22: (1, 0, 0, 1),
      26: (1, 1, 0, 1),
    }

    # Certify the local tile independently.  Its exact nonnegative zero set
    # is the 16-row input/state graph used by the arithmetic witnesses.
    def state_tile_energy(bits: Sequence[int]) -> int:
      energy = sum(
        state_tile[index] * bits[index] for index in range(8)
      )
      position = 8
      for first in range(8):
        for second in range(first + 1, 8):
          energy += (
            state_tile[position] * bits[first] * bits[second]
          )
          position += 1
      return energy + state_tile[position]

    for low in itertools.product((0, 1), repeat=4):
      low_mask = sum(bit << index for index, bit in enumerate(low))
      residual = sum(
        weight for mask, weight in residual_coefficients.items()
        if low_mask & mask == mask
      ) % modulus
      expected_state = state_words[residual // 64]
      for state in itertools.product((0, 1), repeat=4):
        energy = state_tile_energy((*low, *state))
        if energy < 0 or (energy == 0) != (state == expected_state):
          raise AssertionError("invalid modulus-2048 residual-state tile")

    witness_list = []
    semantics = set()
    for mask in range(1 << (exponent - 1)):
      free = tuple((mask >> bit) & 1 for bit in range(exponent - 1))
      majority_values = tuple(
        int(sum(free[bit] for bit in bits) >= 2)
        for bits, _weight in majorities
      )
      low_mask = mask & 0b1111
      residual = sum(
        weight for term, weight in residual_coefficients.items()
        if low_mask & term == term
      ) % modulus
      state = state_words[residual // 64]
      left = (1, *free, *majority_values, *state)
      right = (1, *free)
      original = left + right
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError("invalid residual-state semantic witness")
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError("residual-state witness has nonzero energy")
      semantics.add(semantic)
      witness_list.append((semantic, original, ()))
    expected_semantics = {
      (residue, target * pow(residue, -1, modulus) % modulus)
      for residue in range(1, modulus, 2)
    }
    if semantics != expected_semantics:
      raise AssertionError(
        "residual-state witnesses do not cover every unit"
      )
    witnesses = tuple(witness_list)
  elif signed_majority_r12:
    # Each signed-majority summand is nonnegative and has exactly the desired
    # graph as its zero set.  Enumerate the complete inverse chart as an
    # independent arithmetic and assembled-energy check.
    witness_list = []
    semantics = set()
    for mask in range(1 << (exponent - 1)):
      free = tuple((mask >> bit) & 1 for bit in range(exponent - 1))
      gate_values = tuple(
        int(sum(free[bit] ^ complement
                for bit, complement in zip(inputs, complements)) >= 2)
        for inputs, complements, _weight in signed_majorities
      )
      left = (1, *free, *gate_values)
      right = (1, *free)
      original = left + right
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError("invalid signed-majority semantic witness")
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError(
          "signed-majority witness has nonzero energy"
        )
      semantics.add(semantic)
      witness_list.append((semantic, original, ()))
    expected_semantics = {
      (residue, target * pow(residue, -1, modulus) % modulus)
      for residue in range(1, modulus, 2)
    }
    if semantics != expected_semantics:
      raise AssertionError(
        "signed-majority witnesses do not cover every unit"
      )
    witnesses = tuple(witness_list)
  elif exponent <= 12:
    # Every QUBO term is a fixed-bit, copy, or Rosenberg AND penalty.  The
    # common zero set is therefore exactly the inverse-polynomial graph.
    witness_list = []
    semantics = set()
    for mask in range(1 << (exponent - 1)):
      monomials = tuple(
        int(mask & monomial == monomial) for monomial in monomial_masks
      )
      majority_values = tuple(
        int(sum(bool(mask & bit) for bit in bits) >= 2)
        for bits, _weight in majorities
      )
      left = monomials + majority_values
      free = tuple(
        (mask >> bit) & 1 for bit in range(exponent - 1)
      )
      right = (1, *free)
      original = left + right
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError(
          "invalid inverse-polynomial semantic witness"
        )
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError(
          "inverse-polynomial witness has nonzero energy"
        )
      semantics.add(semantic)
      witness_list.append((semantic, original, ()))
    expected_semantics = {
      (residue, target * pow(residue, -1, modulus) % modulus)
      for residue in range(1, modulus, 2)
    }
    if semantics != expected_semantics:
      raise AssertionError(
        "inverse-polynomial witnesses do not cover every unit"
      )
    witnesses = tuple(witness_list)
  else:
    # Packed Newton inversion was checked before the exact Boolean-lattice
    # finite differences.  Together with the fixed/copy/Rosenberg graph,
    # this proves that the common zero set is the target inverse relation
    # without retaining an exponentially large witness table.
    witnesses = ()

  if exponent == 8 and not _legacy_two_gate_lift:
    # Complementing a Boolean variable is a gauge transformation of a QUBO.
    # The decoded radix is preserved by negating the corresponding weight
    # modulo 256 and absorbing the affine offset into the unflipped fixed-one
    # coordinate on that operand.  Exhaustive minimization over all 2**18
    # gauges gives 1,968 max-Q=2 choices.  Mask 10506 is the first such gauge
    # that leaves both fixed-one coordinates untouched.
    gauge_mask = 10506
    flips = tuple(
      (gauge_mask >> index) & 1 for index in range(problem.n)
    )
    signs = tuple(1 - 2 * flip for flip in flips)
    if flips[0] or flips[len(problem.left_basis)]:
      raise AssertionError("the modulus-256 gauge flips a fixed coordinate")

    old_linear = list(coefficients[:problem.n])
    old_pairs: dict[tuple[int, int], int | float] = {}
    offset = problem.n
    for first in range(problem.n):
      for second in range(first + 1, problem.n):
        old_pairs[first, second] = coefficients[offset]
        offset += 1
    old_constant = coefficients[-1]
    new_linear = [
      old_linear[index] * signs[index]
      + sum(
        old_pairs[
          (other, index) if other < index else (index, other)
        ] * signs[index] * flips[other]
        for other in range(problem.n) if other != index
      )
      for index in range(problem.n)
    ]
    new_pairs = {
      pair: value * signs[pair[0]] * signs[pair[1]]
      for pair, value in old_pairs.items()
    }
    new_constant = (
      old_constant
      + sum(
        old_linear[index] * flips[index]
        for index in range(problem.n)
      )
      + sum(
        value * flips[first] * flips[second]
        for (first, second), value in old_pairs.items()
      )
    )
    coefficients = _assemble_coefficients(
      problem.n, 0, new_linear, new_pairs, new_constant
    )

    def gauged_basis(
        basis: Sequence[int], start: int
    ) -> tuple[int, ...]:
      affine_offset = sum(
        weight * flips[start + index]
        for index, weight in enumerate(basis)
      ) % modulus
      transformed = [
        weight * signs[start + index] % modulus
        for index, weight in enumerate(basis)
      ]
      transformed[0] = (transformed[0] + affine_offset) % modulus
      if any(weight == 0 for weight in transformed):
        raise AssertionError("the modulus-256 gauge created a zero weight")
      return tuple(transformed)

    problem = ExistentialModularMultiplicationProblem(
      modulus,
      target,
      gauged_basis(problem.left_basis, 0),
      gauged_basis(problem.right_basis, len(problem.left_basis)),
    )
    verified, message, witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, coefficients, 0
      )
    )
    if not verified:
      raise AssertionError(f"invalid modulus-256 QUBO gauge: {message}")
    if max(map(abs, coefficients)) != 2:
      raise AssertionError("the modulus-256 gauge lost its max-Q=2 bound")
  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=auxiliary_bits,
    coefficients=coefficients,
    message=(
      "solver-free affine inverse cube"
      if exponent <= 6 else
      "solver-free affine inverse cube with one majority radix lift"
      if exponent == 7 else
      "solver-free affine inverse cube with two radix lifts and two gates"
      if _legacy_two_gate_lift else
      "solver-free inverse polynomial with two majority radix lifts "
      "and an exact max-Q=2 complement gauge"
      if exponent == 8 else
      "solver-free modular inverse polynomial with six majority lifts "
      "and one exact four-state residual tile"
      if state_block_r11 else
      "solver-free modular inverse polynomial in fourteen signed-majority "
      "radix coordinates"
      if signed_majority_r12 else
      "solver-free modular inverse polynomial with optimized lifts"
      if exponent <= 12 else
      "solver-free modular inverse polynomial with shared AND DAG"
    ),
    zero_witnesses=witnesses,
  )


def _affine_restrict_dyadic_unit_leaf(
    lifted: ExistentialModularMultiplicationProblem,
    encoding: ModularQuboEncoding,
    exponent: int,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Remove the two fixed odd-parity coordinates from a dyadic unit leaf.

  Every satisfying unit assignment has one coordinate on each operand fixed
  to one.  Treating those coordinates as affine radix offsets and restricting
  the exact nonnegative QUBO to that face removes two logical variables.  No
  optimization or synthesis is performed, so exactness follows immediately
  from the parent construction.
  """
  if encoding.nsubs or not encoding.coefficients:
    raise ValueError("the affine restriction requires a dense zero-aux leaf")
  witnesses = tuple(encoding.zero_witnesses)
  left_width = len(lifted.left_basis)
  side_ranges = (range(left_width), range(left_width, lifted.n))
  fixed = []
  for coordinates in side_ranges:
    choices = [
      coordinate for coordinate in coordinates
      if all(original[coordinate] == 1
             for _semantic, original, _auxiliary in witnesses)
    ]
    if not choices:
      raise AssertionError("a dyadic operand lost its fixed unit coordinate")
    fixed.append(choices[0])
  fixed_set = set(fixed)
  kept = tuple(index for index in range(lifted.n) if index not in fixed_set)

  coefficients = tuple(map(int, encoding.coefficients))
  linear = list(coefficients[:lifted.n])
  pairs = {}
  position = lifted.n
  for first in range(lifted.n):
    for second in range(first + 1, lifted.n):
      pairs[first, second] = coefficients[position]
      position += 1
  constant = coefficients[-1] + sum(linear[index] for index in fixed)
  constant += pairs[min(fixed), max(fixed)]
  reduced_linear = [
    linear[index] + sum(
      pairs[min(index, fixed_index), max(index, fixed_index)]
      for fixed_index in fixed
    )
    for index in kept
  ]
  reduced_pairs = {
    (first, second): pairs[kept[first], kept[second]]
    for first in range(len(kept))
    for second in range(first + 1, len(kept))
  }
  reduced_coefficients = _assemble_coefficients(
    len(kept), 0, reduced_linear, reduced_pairs, constant,
  )

  left_fixed, right_fixed = fixed
  left_local = left_fixed
  right_local = right_fixed - left_width
  problem = AffineModularMultiplicationProblem(
    lifted.modulus, lifted.target,
    lifted.left_basis[left_local],
    tuple(
      weight for index, weight in enumerate(lifted.left_basis)
      if index != left_local
    ),
    lifted.right_basis[right_local],
    tuple(
      weight for index, weight in enumerate(lifted.right_basis)
      if index != right_local
    ),
    _coverage_proved=True,
  )
  reduced_witnesses = tuple(
    (
      semantic,
      tuple(bit for index, bit in enumerate(original) if index in kept),
      auxiliary,
    )
    for semantic, original, auxiliary in witnesses
  )
  if len({semantic for semantic, _original, _auxiliary in reduced_witnesses}) \
      != 1 << (exponent - 1):
    raise AssertionError("the affine restriction lost a unit inverse fiber")
  return problem, ModularQuboEncoding(
    n=problem.n, nsubs=0, coefficients=reduced_coefficients,
    status="sat",
    message=(
      "solver-free affine-offset dyadic inverse leaf obtained by fixing "
      "the two odd-parity coordinates"
    ),
    zero_witnesses=reduced_witnesses,
  )


def direct_power_of_two_affine_unit_product_qubo(
    exponent: int,
    target: int = 1,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Return the compact affine-offset restriction of the dyadic unit leaf."""
  return _affine_restrict_dyadic_unit_leaf(
    *direct_power_of_two_unit_product_qubo(exponent, target), exponent,
  )


def direct_power_of_two_unit_product_qubo_q2(
    exponent: int,
    target: int = 1,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Return a max-coefficient-two unit leaf through exponent twenty-six.

  For exponents two through six the compact affine construction already has
  nonconstant coefficients in ``[-2, 2]``. Exponent seven uses a solver-free
  15-variable OR trace-sector certificate, and exponent eight uses the
  exact 18-variable complement gauge.  At higher widths the five-variable
  penalty

  ``ab+ac+bc-(a+b+c)(z+w)-zw+2z+2w``

  is nonnegative and vanishes exactly when both ``z`` and ``w`` equal the
  majority of ``a,b,c``.  The analogous duplicated-output AND tile handles
  the residual monomial DAG at exponents eleven and twelve.  Correction
  weights are split by peeling off powers of two, and congruent top-weight
  clone pairs route repeated interactions without coefficient accumulation.
  The resulting exact zero-auxiliary sizes at exponents 9, 10, 11, and 12 are
  22, 27, 55, and 64. Exponents nine and ten use separately verified finite
  multi-output trace-sector relation cells and common-XOR lifts; the latter
  splits one exposed product radix weight. No all-width linear-size
  extrapolation is made from these improvements. The exponent-twelve leaf uses a balanced bijective
  2-adic chart rather than ordinary binary directions.  Their complete
  coefficient alphabet is
  ``{-2,-1,0,1,2}``.  Multiplying the right radix by any odd target transports
  the QUBO unchanged.  From exponent thirteen onward, a fixed searched
  12-direction 2-adic chart is lifted by appending ordinary binary high
  directions.  Its support is enumerated sparsely from valuation partitions:
  keep one constant/singleton copy and duplicate every nonlinear monomial.
  For support size ``s`` this gives exactly ``2*s`` variables before exact
  majority substitutions.  The implementation is conservatively capped at
  exponent twenty-six because the legacy dense coefficient-vector
  serialization, unlike the interaction graph, is quadratic in the number
  of variables.
  """
  if exponent < 2 or exponent > 26:
    raise ValueError("the direct max-Q=2 construction supports 2 <= r <= 26")
  if exponent < 7:
    problem, encoding = direct_power_of_two_unit_product_qubo(
      exponent, target
    )
    if max(map(abs, encoding.coefficients[:-1]), default=0) > 2:
      raise AssertionError("affine power-of-two leaf exceeded max-Q=2")
    return problem, encoding
  if exponent == 7:
    from .sector_trace_inverse import sector_trace_128_disjoint

    if target % 2 != 1:
      raise ValueError("target must be odd modulo the power of two")
    left_basis, raw_right, coefficients, rows = sector_trace_128_disjoint()
    right_basis = tuple(
      target * int(weight) % 128 for weight in raw_right
    )
    problem = ExistentialModularMultiplicationProblem(
      128, target % 128, left_basis, right_basis
    )
    encoding = ModularQuboEncoding(
      n=problem.n,
      nsubs=0,
      coefficients=coefficients,
      message="solver-free finite OR trace-sector COPY lift with max-Q=2",
      zero_witnesses=tuple(
        (problem.residues(row), row, ()) for row in rows
      ),
    )
    return problem, encoding
  if exponent == 8:
    problem, encoding = direct_power_of_two_unit_product_qubo(
      exponent, target
    )
    if max(map(abs, encoding.coefficients), default=0) > 2:
      raise AssertionError("the compact modulus-256 gauge exceeded max-Q=2")
    return problem, encoding
  if exponent == 9:
    return _direct_power_of_two_unit_product_qubo_q2_compact_r9(target)
  if exponent == 10:
    from .sector_trace_inverse import sector_trace_1024_disjoint

    target %= 1024
    if target % 2 != 1:
      raise ValueError("target must be odd modulo the power of two")
    left, right, coefficients, rows = sector_trace_1024_disjoint()
    right = tuple(target*w % 1024 for w in right)
    problem = ExistentialModularMultiplicationProblem(1024, target, left, right)
    return problem, ModularQuboEncoding(
      n=problem.n, nsubs=0, coefficients=coefficients,
      message="finite split-product trace-sector relation cell with all COPY/offset costs; max-Q2",
      zero_witnesses=tuple((problem.residues(row), row, ()) for row in rows),
    )
  if exponent == 11:
    return _direct_power_of_two_unit_product_qubo_q2_r11(target)
  if exponent == 12:
    return _direct_power_of_two_unit_product_qubo_q2_r12(target)
  if exponent >= 13:
    return _direct_power_of_two_unit_product_qubo_q2_standard_dag(
      exponent, target
    )

  modulus = 256
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")

  left_basis = (1, 2, 4, 8, 16, 32, 64, 128)
  right_basis_for_one = (
    1, 170, 204, 56, 240, 224, 192, 128,
    64, 128, 64, 64,
  )
  right_basis = tuple(
    target * weight % modulus for weight in right_basis_for_one
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )
  variable_count = problem.n
  linear = [0] * variable_count
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def copy(first: int, second: int) -> None:
    add_linear(first, 1)
    add_linear(second, 1)
    add_pair(first, second, -2)

  def duplicated_majority(
      inputs: tuple[int, int, int], outputs: tuple[int, int]
  ) -> None:
    # ab+ac+bc-(a+b+c)(z+w)-zw+2z+2w.
    for first, second in itertools.combinations(inputs, 2):
      add_pair(first, second, 1)
    for input_bit in inputs:
      for output in outputs:
        add_pair(input_bit, output, -1)
    add_pair(outputs[0], outputs[1], -1)
    add_linear(outputs[0], 2)
    add_linear(outputs[1], 2)

  right_offset = len(left_basis)
  fixed_one(0)
  fixed_one(right_offset)
  for bit in range(1, 8):
    copy(bit, right_offset + bit)
  duplicated_majority(
    (1, 2, 3), (right_offset + 8, right_offset + 9)
  )
  duplicated_majority(
    (1, 2, 4), (right_offset + 10, right_offset + 11)
  )
  coefficients = _assemble_coefficients(
    variable_count, 0, linear, pairs, constant
  )
  if max(map(abs, coefficients[:-1]), default=0) > 2:
    raise AssertionError("dyadic majority lift exceeded max-Q=2")

  # Verify the local penalty independently, then construct all 128 semantic
  # witnesses.  Because the full QUBO is a sum of fixed-bit, copy, and these
  # nonnegative local penalties, this also proves exactness globally.
  for a, b, c, z, w in itertools.product((0, 1), repeat=5):
    penalty = (
      a * b + a * c + b * c
      - (a + b + c) * (z + w) - z * w + 2 * z + 2 * w
    )
    valid = z == w == int(a + b + c >= 2)
    if penalty < 0 or (penalty == 0) != valid:
      raise AssertionError("invalid duplicated-majority max-Q=2 penalty")

  witnesses = []
  semantics = set()
  for mask in range(1 << 7):
    free = tuple((mask >> bit) & 1 for bit in range(7))
    first = int(sum(free[index] for index in (0, 1, 2)) >= 2)
    second = int(sum(free[index] for index in (0, 1, 3)) >= 2)
    original = (
      (1, *free)
      + (1, *free, first, first, second, second)
    )
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("dyadic majority lift decoded the wrong inverse")
    if qubo_energy(coefficients, original, ()) != 0:
      raise AssertionError("dyadic majority witness has nonzero energy")
    semantics.add(semantic)
    witnesses.append((semantic, original, ()))
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(1, modulus, 2)
  }
  if semantics != expected:
    raise AssertionError("dyadic majority lift misses a unit residue")

  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=coefficients,
    message=(
      "solver-free dyadic inverse lift with two duplicated-majority "
      "max-Q=2 penalties"
    ),
    zero_witnesses=tuple(witnesses),
  )


def _direct_power_of_two_affine_unit_product_qubo_q2_r9(
    target: int,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Return the exact 20-variable strict max-Q2 leaf at ``r=9``.

  A Boolean gauge of the compact inverse chart followed by an exact
  coefficient repair suffices: no radix split or auxiliary coordinate is
  needed.  Every coefficient, including the additive constant, lies in
  ``[-2,2]``.  The complete ``2**20`` cube is covered by a regression test;
  construction itself is solver-free.
  """
  modulus = 512
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  left_offset = 245
  left_basis = (
    170, 308, 456, 272, 480, 448,
    384, 256, 256, 384, 448, 256,
  )
  right_offset_for_one = 3
  right_basis_for_one = (510, 4, 8, 16, 32, 64, 128, 256)
  problem = AffineModularMultiplicationProblem(
    modulus, target,
    left_offset, left_basis,
    target * right_offset_for_one % modulus,
    tuple(target * weight % modulus for weight in right_basis_for_one),
    _coverage_proved=True,
  )
  # Sparse index form is the canonical transcription of the independently
  # archived certificate.  Keeping the reconstruction explicit prevents a
  # visually dense run of zeros from shifting one pair coefficient.
  sparse_coefficients = {
    0: 1, 2: 1, 4: 1, 5: 1, 6: 1, 7: 1, 9: 2, 10: 2, 11: 1,
    12: 2, 14: 2, 15: 2, 17: 1, 18: 1, 19: 1, 20: -1, 21: -1,
    28: -1, 29: -1, 31: 2, 45: -1, 50: 2, 57: -1, 66: -1,
    68: 2, 69: -1, 84: -1, 85: 2, 101: -2, 116: -2, 130: -2,
    143: -2, 147: -2, 148: 1, 151: 2, 157: 1, 158: -2,
    160: -2, 166: 1, 167: -2, 168: -2, 174: 2, 176: -2,
    177: -2, 182: -2, 183: -2, 184: -2, 185: -1, 189: 1,
    190: 1, 191: 1, 210: 2,
  }
  coefficients = tuple(
    sparse_coefficients.get(index, 0)
    for index in range(_coefficient_count(problem.n, 0))
  )
  if len(coefficients) != _coefficient_count(problem.n, 0):
    raise AssertionError("malformed compact modulus-512 certificate")
  if max(map(abs, coefficients), default=0) > 2:
    raise AssertionError("compact modulus-512 certificate exceeded max-Q2")

  _source_problem, source = direct_power_of_two_affine_unit_product_qubo(9)
  gauge = 4366
  witnesses = []
  for _semantic, original, _auxiliary in source.zero_witnesses:
    transformed = tuple(
      int(bit) ^ ((gauge >> index) & 1)
      for index, bit in enumerate(original)
    )
    semantic = problem.residues(transformed)
    if qubo_energy(coefficients, transformed, ()) != 0:
      raise AssertionError("compact modulus-512 witness has nonzero energy")
    witnesses.append((semantic, transformed, ()))
  if len({semantic for semantic, _original, _auxiliary in witnesses}) != 256:
    raise AssertionError("compact modulus-512 leaf lost a unit semantic")
  return problem, ModularQuboEncoding(
    n=problem.n, nsubs=0, coefficients=coefficients,
    message=(
      "verified 20-variable affine dyadic max-Q2 leaf from a Boolean gauge "
      "and exact coefficient repair"
    ),
    zero_witnesses=tuple(witnesses),
  )


def _direct_power_of_two_affine_unit_product_qubo_q2_r10(
    target: int,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Return the exact 24-variable ``3r-6`` max-Q2 leaf at ``r=10``.

  The compact copy/majority inverse chart is complemented by gauge 41022 and
  its coefficients are repaired inside the strict integer box ``[-2,2]``.
  The archived certificate was verified on all ``2**24`` Boolean words.  This
  routine merely transcribes that certificate and retargets its right affine
  decoder, so construction is solver-free.
  """
  modulus = 1024
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  left_offset = 853
  left_basis = (
    682, 820, 456, 784, 32, 64, 896, 768, 512,
    256, 384, 512, 768, 64, 512,
  )
  right_offset_for_one = 3
  right_basis_for_one = (1022, 4, 8, 16, 32, 64, 128, 256, 512)
  problem = AffineModularMultiplicationProblem(
    modulus, target,
    left_offset, left_basis,
    target * right_offset_for_one % modulus,
    tuple(target * weight % modulus for weight in right_basis_for_one),
    _coverage_proved=True,
  )
  sparse_coefficients = {
    0: 1, 1: 2, 4: -1, 5: 1, 6: 1, 7: 1, 8: 1, 9: 2,
    10: 1, 11: 2, 12: 2, 13: 2, 14: 1, 15: 1, 16: 2,
    17: 1, 18: 2, 19: 1, 20: 2, 21: 1, 22: 1, 23: 1,
    24: -1, 25: -1, 32: -1, 34: -1, 35: -1, 38: 2, 39: 1,
    50: -1, 58: -2, 61: 2, 62: -1, 65: -1, 79: -1, 83: 2,
    91: -1, 104: 2, 106: -1, 124: 2, 139: -1, 141: -1,
    143: 2, 161: -2, 178: -2, 194: -2, 200: 1, 202: -2,
    203: -2, 213: 2, 214: -2, 216: -2, 225: 1, 226: -2,
    230: -2, 236: 1, 237: -2, 240: -2, 246: -2, 248: 1,
    255: 2, 257: -2, 259: -2, 264: -2, 265: -2, 266: -2,
    267: -2, 268: -1, 273: 1, 274: 1, 279: 1, 280: 1,
    286: -1, 300: 2,
  }
  coefficients = tuple(
    sparse_coefficients.get(index, 0)
    for index in range(_coefficient_count(problem.n, 0))
  )
  if max(map(abs, coefficients), default=0) > 2:
    raise AssertionError("compact modulus-1024 certificate exceeded max-Q2")

  _source_problem, source = direct_power_of_two_affine_unit_product_qubo(10)
  gauge = 41022
  witnesses = []
  for _semantic, original, _auxiliary in source.zero_witnesses:
    transformed = tuple(
      int(bit) ^ ((gauge >> index) & 1)
      for index, bit in enumerate(original)
    )
    semantic = problem.residues(transformed)
    if qubo_energy(coefficients, transformed, ()) != 0:
      raise AssertionError("compact modulus-1024 witness has nonzero energy")
    witnesses.append((semantic, transformed, ()))
  if len({semantic for semantic, _original, _auxiliary in witnesses}) != 512:
    raise AssertionError("compact modulus-1024 leaf lost a unit semantic")
  return problem, ModularQuboEncoding(
    n=problem.n, nsubs=0, coefficients=coefficients,
    message=(
      "verified 3r-6 affine dyadic max-Q2 leaf from the nested majority "
      "chart, Boolean gauge, and exact coefficient repair"
    ),
    zero_witnesses=tuple(witnesses),
  )


def direct_power_of_two_affine_unit_product_qubo_q2(
    exponent: int,
    target: int = 1,
) -> tuple[AffineModularMultiplicationProblem, ModularQuboEncoding]:
  """Return a max-Q-two affine-offset dyadic leaf for exponent >= 8."""
  if exponent == 9:
    return _direct_power_of_two_affine_unit_product_qubo_q2_r9(target)
  if exponent == 10:
    return _direct_power_of_two_affine_unit_product_qubo_q2_r10(target)
  lifted, encoding = direct_power_of_two_unit_product_qubo_q2(
    exponent, target
  )
  problem, restricted = _affine_restrict_dyadic_unit_leaf(
    lifted, encoding, exponent
  )
  if max(map(abs, restricted.coefficients), default=0) > 2:
    raise ValueError(
      "fixing the parity coordinates does not preserve max-Q=2 at this width"
    )
  return problem, restricted


def direct_power_of_two_wrapped_affine_unit_product_qubo(
    exponent: int,
    target: int = 1,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Restore full zero-offset ports to the verified finite affine Q2 leaves.

  For x=a+L.z and y=b+R.w, prepend ports A,B of weights a,b and use
  E_new(z,w,A,B)=E_old(z,w)+1-A*B. The nonnegative added penalty vanishes
  exactly at A=B=1, where the original affine decoder is recovered. Thus
  every unit inverse pair has a zero, every invalid pair has energy >=1,
  and no auxiliary state is added. The two new coordinates are radix ports.

  This proof inherits the existing exact affine certificates at r=8..10;
  it is not an all-width inverse recurrence. Counts are 18/22/26 variables.
  Programmable coefficients are <=2; literal maxQ is 2/3/3 because the
  constant increases by one. Separate sparse/dense whole-source-cube audits
  and all four polynomial restriction identities validate the construction.
  """
  if exponent not in (8,9,10):
    raise ValueError('this finite verified affine wrapper supports exponents 8 through 10')
  old,encoding=direct_power_of_two_affine_unit_product_qubo_q2(exponent,target)
  if encoding.nsubs or encoding.status!='sat':
    raise AssertionError('exact aux-free affine source required')
  left=(old.left_offset,*old.left_basis)
  right=(old.right_offset,*old.right_basis)
  for basis in (left,right):
    residues={0}
    for weight in basis:
      residues |= {(value+weight) % old.modulus for value in tuple(residues)}
    if residues!=set(range(old.modulus)):
      raise AssertionError('wrapped radix omits a full-interface residue')
  problem=ExistentialModularMultiplicationProblem(old.modulus,old.target,left,right,
                                                _coverage_proved=True)
  split=len(old.left_basis)
  positions=[i+1 if i<split else i+2 for i in range(old.n)]
  q=tuple(map(int,encoding.coefficients))
  linear=[0]*problem.n
  for i in range(old.n):
    linear[positions[i]]=q[i]
  pairs={(0,split+1):-1}
  column=old.n
  for i in range(old.n):
    for j in range(i+1,old.n):
      pairs[positions[i],positions[j]]=q[column]
      column+=1
  coefficients=_assemble_coefficients(problem.n,0,linear,pairs,q[-1]+1)
  witnesses=[]
  for semantic,original,auxiliary in encoding.zero_witnesses:
    new_original=(1,*original[:split],1,*original[split:])
    if (auxiliary or problem.residues(new_original)!=semantic
        or qubo_energy(coefficients,new_original,())!=0):
      raise AssertionError('exact affine wrapper witness identity failed')
    witnesses.append((semantic,new_original,()))
  return problem,ModularQuboEncoding(n=problem.n,nsubs=0,coefficients=coefficients,
      status='sat',message='finite exact affine-to-zero-offset two-port unit leaf',
      zero_witnesses=tuple(witnesses))


def direct_power_of_two_unit_product_qubo_q2_sparse(
    exponent: int,
    target: int = 1,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Return the coefficient-two dyadic leaf in sparse BQM form.

  This is the scalable serialization of
  :func:`direct_power_of_two_unit_product_qubo_q2`.  Widths through 26 use
  exactly the same routed construction, but omit the legacy dense
  ``O(n**2)`` coefficient tuple.  The lifted support proof remains valid
  through exponent 40; those larger widths are exposed here so topology and
  hardware-resource studies do not allocate a mostly-zero dense matrix.

  Nonzero linear terms are represented by ``(i, i, bias)`` entries in
  ``encoding.sparse_terms`` and quadratic terms by ``(i, j, bias)`` with
  ``i < j``.  ``encoding.sparse_constant`` stores the energy offset.
  """
  if exponent < 13:
    problem, encoding = direct_power_of_two_unit_product_qubo_q2(
      exponent, target
    )
    variable_count = problem.n + encoding.nsubs
    pair_count = variable_count * (variable_count - 1) // 2
    linear = encoding.coefficients[:variable_count]
    quadratic = encoding.coefficients[
      variable_count:variable_count + pair_count
    ]
    cursor = 0
    sparse_terms = [
      (index, index, value)
      for index, value in enumerate(linear) if value
    ]
    for first in range(variable_count):
      for second in range(first + 1, variable_count):
        value = quadratic[cursor]
        if value:
          sparse_terms.append((first, second, value))
        cursor += 1
    return problem, replace(
      encoding,
      coefficients=(),
      sparse_terms=tuple(sparse_terms),
      sparse_constant=encoding.coefficients[-1],
    )
  if exponent > 40:
    raise ValueError("the sparse max-Q=2 construction supports r <= 40")
  return _direct_power_of_two_unit_product_qubo_q2_standard_dag(
    exponent, target, sparse_output=True
  )


def _direct_power_of_two_unit_product_qubo_q2_r9(
    target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the exact dyadic max-Q-two leaf modulo 512.

  The ordinary inverse polynomial has four majority corrections with
  weights 256, 384, 448, and 256.  Write these as

  ``128+128, 128+256, 64+128+128+128, 128+128``.

  The 448 correction consequently uses two independent copies of the
  duplicated-majority tile.  Splitting the binary weights 4 and 8 into
  ``2+2`` and ``4+4`` supplies enough identical input coordinates to route
  those five tiles without any input-pair coefficient exceeding two.
  """
  modulus = 512
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")

  # Constant and singleton inverse coordinates, followed by the dyadic
  # expansions of the four majority corrections.
  left_basis = (
    1, 170, 204, 56, 240, 480, 448, 384, 256,
    128, 128,
    128, 256,
    64, 128, 128, 128,
    128, 128,
  )
  # Split input weights 4 and 8.  All added radix coordinates are powers of
  # two, and equality tiles ensure that their decoded sum remains binary.
  right_basis_for_one = (
    1, 2, 2, 2, 4, 4, 16, 32, 64, 128, 256,
  )
  right_basis = tuple(
    target * weight % modulus for weight in right_basis_for_one
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )
  linear = [0] * problem.n
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def copy(first: int, second: int) -> None:
    add_linear(first, 1)
    add_linear(second, 1)
    add_pair(first, second, -2)

  def duplicated_majority(
      inputs: tuple[int, int, int], outputs: tuple[int, int]
  ) -> None:
    for first, second in itertools.combinations(inputs, 2):
      add_pair(first, second, 1)
    for input_bit in inputs:
      for output in outputs:
        add_pair(input_bit, output, -1)
    add_pair(outputs[0], outputs[1], -1)
    add_linear(outputs[0], 2)
    add_linear(outputs[1], 2)

  right_offset = len(left_basis)
  fixed_one(0)
  fixed_one(right_offset)

  # Right coordinates for the eight free input bits.  Bits one and two have
  # two equal copies because their weights were split above.
  input_coordinates = (
    (right_offset + 1,),
    (right_offset + 2, right_offset + 3),
    (right_offset + 4, right_offset + 5),
    (right_offset + 6,),
    (right_offset + 7,),
    (right_offset + 8,),
    (right_offset + 9,),
    (right_offset + 10,),
  )
  for bit, coordinates in enumerate(input_coordinates):
    copy(1 + bit, coordinates[0])
    for first, second in zip(coordinates, coordinates[1:]):
      copy(first, second)

  x0 = input_coordinates[0][0]
  x1a, x1b = input_coordinates[1]
  x2a, x2b = input_coordinates[2]
  x3 = input_coordinates[3][0]
  x4 = input_coordinates[4][0]
  # Majority (0,1,4), weight 256 = 128+128.
  duplicated_majority((x0, x1a, x4), (9, 10))
  # Majority (0,1,3), weight 384 = 128+256.
  duplicated_majority((x0, x1b, x3), (11, 12))
  # Majority (0,1,2), weight 448 = 64+128+128+128.  Use one
  # duplicated-majority tile for each pair of output copies.
  duplicated_majority((x0, x1a, x2a), (13, 14))
  duplicated_majority((x0, x1b, x2b), (15, 16))
  # Majority (0,2,3), weight 256 = 128+128.
  duplicated_majority((x0, x2a, x3), (17, 18))

  coefficients = _assemble_coefficients(
    problem.n, 0, linear, pairs, constant
  )
  if max(map(abs, coefficients[:-1]), default=0) > 2:
    raise AssertionError("modulus-512 dyadic lift exceeded max-Q=2")

  for a, b, c, z, w in itertools.product((0, 1), repeat=5):
    penalty = (
      a * b + a * c + b * c
      - (a + b + c) * (z + w) - z * w + 2 * z + 2 * w
    )
    valid = z == w == int(a + b + c >= 2)
    if penalty < 0 or (penalty == 0) != valid:
      raise AssertionError("invalid duplicated-majority max-Q=2 penalty")

  witnesses = []
  semantics = set()
  for mask in range(1 << 8):
    free = tuple((mask >> bit) & 1 for bit in range(8))
    majority_values = (
      int(sum(free[index] for index in (0, 1, 4)) >= 2),
      int(sum(free[index] for index in (0, 1, 3)) >= 2),
      int(sum(free[index] for index in (0, 1, 2)) >= 2),
      int(sum(free[index] for index in (0, 2, 3)) >= 2),
    )
    first, second, third, fourth = majority_values
    left = (
      (1, *free)
      + (first, first)
      + (second, second)
      + (third, third, third, third)
      + (fourth, fourth)
    )
    right = (
      1, free[0], free[1], free[1], free[2], free[2], *free[3:]
    )
    original = left + right
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError("modulus-512 dyadic lift decoded the wrong inverse")
    if qubo_energy(coefficients, original, ()) != 0:
      raise AssertionError("modulus-512 dyadic witness has nonzero energy")
    semantics.add(semantic)
    witnesses.append((semantic, original, ()))
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(1, modulus, 2)
  }
  if semantics != expected:
    raise AssertionError("modulus-512 dyadic lift misses a unit residue")

  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=coefficients,
    message=(
      "solver-free dyadic inverse lift with split inputs and five "
      "duplicated-majority max-Q=2 penalties"
    ),
    zero_witnesses=tuple(witnesses),
  )


def _compose_dyadic_majority_inverse_leaf(
    exponent: int,
    target: int,
    singleton_basis: Sequence[int],
    input_parts: Sequence[Sequence[int]],
    corrections: Sequence[
      tuple[
        tuple[int, int, int],
        int,
        Sequence[int],
        Sequence[tuple[int, int, int]],
      ]
    ],
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Compose a max-Q-two inverse leaf from routed dyadic majority tiles.

  ``singleton_basis`` contains the inverse constant and its free singleton
  coordinates.  Each list in ``input_parts`` is a power-of-two expansion of
  the corresponding ordinary binary input weight.  A correction specifies
  its majority triple, original radix weight, an even-length power-of-two
  expansion, and one clone-selection route for every output pair.
  """
  modulus = 1 << exponent
  target %= modulus
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  if len(singleton_basis) != exponent:
    raise ValueError("the singleton basis must have exponent coordinates")
  if len(input_parts) != exponent - 1:
    raise ValueError("one input expansion is required per free binary bit")

  normalized_input_parts = tuple(
    tuple(int(weight) for weight in parts) for parts in input_parts
  )
  for bit, parts in enumerate(normalized_input_parts):
    if not parts or any(
        weight <= 0 or weight >= modulus or weight & (weight - 1)
        for weight in parts
    ):
      raise ValueError("input expansions must contain nonzero powers of two")
    if sum(parts) % modulus != 1 << (bit + 1):
      raise ValueError("an input expansion changed its binary radix weight")

  normalized_corrections = []
  output_parts = []
  for triple, weight, parts, routes in corrections:
    triple = tuple(int(bit) for bit in triple)
    parts = tuple(int(part) for part in parts)
    routes = tuple(tuple(int(clone) for clone in route) for route in routes)
    if len(set(triple)) != 3 or any(
        bit < 0 or bit >= exponent - 1 for bit in triple
    ):
      raise ValueError("invalid majority input triple")
    if len(parts) < 2 or len(parts) % 2:
      raise ValueError("majority outputs must be grouped into pairs")
    if any(
        part <= 0 or part >= modulus or part & (part - 1)
        for part in parts
    ):
      raise ValueError("majority expansions must contain powers of two")
    if sum(parts) % modulus != weight % modulus:
      raise ValueError("a majority expansion changed its radix weight")
    if len(routes) != len(parts) // 2:
      raise ValueError("one input route is required per majority tile")
    for route in routes:
      if len(route) != 3 or any(
          clone < 0 or clone >= len(normalized_input_parts[bit])
          for bit, clone in zip(triple, route)
      ):
        raise ValueError("majority route selects a missing input clone")
    start = len(singleton_basis) + len(output_parts)
    output_coordinates = tuple(range(start, start + len(parts)))
    output_parts.extend(parts)
    normalized_corrections.append((
      triple, parts, routes, output_coordinates
    ))

  left_basis = tuple(singleton_basis) + tuple(output_parts)
  right_basis_for_one = (
    1,
    *(weight for parts in normalized_input_parts for weight in parts),
  )
  right_basis = tuple(
    target * weight % modulus for weight in right_basis_for_one
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus, target, left_basis, right_basis
  )
  linear = [0] * problem.n
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def copy(first: int, second: int) -> None:
    add_linear(first, 1)
    add_linear(second, 1)
    add_pair(first, second, -2)

  def duplicated_majority(
      inputs: tuple[int, int, int], outputs: tuple[int, int]
  ) -> None:
    for first, second in itertools.combinations(inputs, 2):
      add_pair(first, second, 1)
    for input_bit in inputs:
      for output in outputs:
        add_pair(input_bit, output, -1)
    add_pair(outputs[0], outputs[1], -1)
    add_linear(outputs[0], 2)
    add_linear(outputs[1], 2)

  right_offset = len(left_basis)
  fixed_one(0)
  fixed_one(right_offset)
  input_coordinates = []
  cursor = right_offset + 1
  for bit, parts in enumerate(normalized_input_parts):
    coordinates = tuple(range(cursor, cursor + len(parts)))
    cursor += len(parts)
    input_coordinates.append(coordinates)
    copy(1 + bit, coordinates[0])
    for first, second in zip(coordinates, coordinates[1:]):
      copy(first, second)

  for triple, _parts, routes, outputs in normalized_corrections:
    for tile, route in enumerate(routes):
      inputs = tuple(
        input_coordinates[bit][clone]
        for bit, clone in zip(triple, route)
      )
      duplicated_majority(
        inputs, (outputs[2 * tile], outputs[2 * tile + 1])
      )

  coefficients = _assemble_coefficients(
    problem.n, 0, linear, pairs, constant
  )
  if max(map(abs, coefficients[:-1]), default=0) > 2:
    raise AssertionError(
      f"modulus-{modulus} routed dyadic lift exceeded max-Q=2"
    )

  witnesses = []
  semantics = set()
  for mask in range(1 << (exponent - 1)):
    free = tuple((mask >> bit) & 1 for bit in range(exponent - 1))
    correction_values = []
    for triple, parts, _routes, _outputs in normalized_corrections:
      majority = int(sum(free[bit] for bit in triple) >= 2)
      correction_values.extend((majority,) * len(parts))
    left = (1, *free, *correction_values)
    right = (
      1,
      *(free[bit] for bit, parts in enumerate(normalized_input_parts)
        for _part in parts),
    )
    original = left + right
    semantic = problem.residues(original)
    if semantic[0] * semantic[1] % modulus != target:
      raise AssertionError(
        f"modulus-{modulus} dyadic lift decoded the wrong inverse"
      )
    if qubo_energy(coefficients, original, ()) != 0:
      raise AssertionError(
        f"modulus-{modulus} dyadic witness has nonzero energy"
      )
    semantics.add(semantic)
    witnesses.append((semantic, original, ()))
  expected = {
    (value, target * pow(value, -1, modulus) % modulus)
    for value in range(1, modulus, 2)
  }
  if semantics != expected:
    raise AssertionError(
      f"modulus-{modulus} dyadic lift misses a unit residue"
    )
  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=coefficients,
    message=(
      "solver-free routed dyadic inverse lift with duplicated-majority "
      "max-Q=2 penalties"
    ),
    zero_witnesses=tuple(witnesses),
  )


def _direct_power_of_two_unit_product_qubo_q2_r10(
    target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the routed dyadic max-Q-two leaf modulo 1024."""
  return _compose_dyadic_majority_inverse_leaf(
    10,
    target,
    (1, 682, 204, 568, 240, 992, 960, 896, 768, 512),
    (
      (2,),
      (1, 1, 2),
      (4, 4),
      (16,),
      (32,),
      (64,),
      (128,),
      (256,),
      (512,),
    ),
    (
      ((0, 2, 3), 256, (128, 128), ((0, 0, 0),)),
      ((0, 1, 3), 384, (128, 256), ((0, 0, 0),)),
      ((0, 1, 5), 512, (256, 256), ((0, 1, 0),)),
      ((0, 1, 4), 768, (256, 512), ((0, 2, 0),)),
      (
        (0, 1, 2), 960, (64, 128, 256, 512),
        ((0, 0, 0), (0, 1, 1)),
      ),
      ((0, 2, 4), 512, (256, 256), ((0, 1, 0),)),
    ),
  )


def _compose_routed_dyadic_inverse_dag_leaf(
    exponent: int,
    target: int,
    singleton_weights: Sequence[int],
    monomials: Sequence[tuple[tuple[int, ...], int]],
    majorities: Sequence[tuple[tuple[int, int, int], int]],
    *,
    right_directions: Sequence[int] | None = None,
    verify_by_enumeration: bool = True,
    sparse_output: bool = False,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile an inverse AND/majority DAG with coefficient alphabet [-2,2].

  Every nonlinear radix coordinate is split into an even number of copies
  and defined by duplicated-output AND or majority tiles.  A single dyadic
  weight is peeled from a non-power-of-two coefficient and the companion
  coordinate retains the remainder; power-of-two coefficients split into
  equal halves.  Further routing capacity is added only in congruent
  zero-sum pairs of the top power of two.
  Tiles are processed from high degree to low degree.  Whenever a node feeds
  several tiles, enough congruent zero-sum dyadic copies are added that every
  tile can use a distinct clone.  Singleton copies on the two operands are
  joined by degree-two equality paths.  Consequently no local coefficient
  accumulates beyond two.
  """
  modulus = 1 << exponent
  top = modulus >> 1
  target %= modulus
  free_count = len(singleton_weights)
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  if free_count < exponent - 1:
    raise ValueError("the inverse chart is too narrow for residue coverage")
  if right_directions is None:
    if free_count != exponent - 1:
      raise ValueError(
        "an expanded chart requires explicit right directions"
      )
    right_directions = tuple(
      1 << (bit + 1) for bit in range(free_count)
    )
  else:
    right_directions = tuple(
      int(weight) % modulus for weight in right_directions
    )
  if len(right_directions) != free_count:
    raise ValueError("one right direction is required per free bit")
  valuations = {
    (weight & -weight).bit_length() - 1
    for weight in right_directions if weight
  }
  if not set(range(1, exponent)) <= valuations:
    if exponent > 16:
      raise ValueError(
        "a non-triangular expanded chart above 16 bits requires an "
        "external residue-coverage certificate"
      )
    covered = _covered_residues(modulus, right_directions)
    if any(residue not in covered for residue in range(0, modulus, 2)):
      raise ValueError(
        "right directions do not cover every even residue"
      )

  monomial_weights = {
    tuple(sorted(bits)): int(weight) % modulus
    for bits, weight in monomials
  }
  if any(len(bits) < 2 for bits in monomial_weights):
    raise ValueError("nonlinear monomial nodes must have degree at least two")
  node_keys = tuple(sorted(
    monomial_weights, key=lambda bits: (len(bits), bits)
  ))
  available = {(bit,) for bit in range(free_count)} | set(node_keys)
  parents: dict[tuple[int, ...], tuple[tuple[int, ...], tuple[int, ...]]] = {}
  for bits in node_keys:
    if len(bits) == 2:
      parents[bits] = ((bits[0],), (bits[1],))
      continue
    choice = next((
      (tuple(bit for bit in bits if bit != removed), (removed,))
      for removed in bits
      if tuple(bit for bit in bits if bit != removed) in available
    ), None)
    if choice is None:
      raise ValueError(f"monomial node {bits!r} has no exposed parent")
    parents[bits] = choice

  def minimum_even_power_split_parts(
      weight: int, minimum_count: int
  ) -> tuple[int, ...]:
    weight %= modulus
    if not weight:
      parts = [top, top]
    elif weight & (weight - 1) == 0:
      if weight == 1:
        raise ValueError("a nonlinear inverse coefficient must be even")
      else:
        parts = [weight // 2, weight // 2]
    else:
      dyadic = weight & -weight
      parts = [dyadic, weight - dyadic]
    if len(parts) % 2:
      parts.extend((top, top))
    required = max(2, minimum_count + (minimum_count & 1))
    while len(parts) < required:
      parts.extend((top, top))
    if len(parts) % 2 or sum(parts) % modulus != weight % modulus:
      raise AssertionError("failed to build an even power-split expansion")
    return tuple(parts)

  monomial_parts = {
    bits: minimum_even_power_split_parts(monomial_weights[bits], 0)
    for bits in node_keys
  }

  # Only repeated *pairs* cause coefficient accumulation.  A clone can feed
  # arbitrarily many different neighbours, so total fanout is the wrong
  # quantity to optimize.  Expand singleton nodes only when a semantic edge
  # has more than two times the Cartesian clone capacity.
  edge_multiplicity: dict[
    tuple[tuple[int, ...], tuple[int, ...]], int
  ] = {}
  for bits in node_keys:
    edge = tuple(sorted(parents[bits]))
    edge_multiplicity[edge] = (
      edge_multiplicity.get(edge, 0) + len(monomial_parts[bits]) // 2
    )
  singleton_clone_counts = {(bit,): 1 for bit in range(free_count)}

  def node_clone_count(node: tuple[int, ...]) -> int:
    if node in singleton_clone_counts:
      return singleton_clone_counts[node]
    return len(monomial_parts[node])

  while True:
    violation = next((
      (edge, multiplicity)
      for edge, multiplicity in edge_multiplicity.items()
      if multiplicity > 2 * (
        node_clone_count(edge[0]) * node_clone_count(edge[1])
      )
    ), None)
    if violation is None:
      break
    edge, _multiplicity = violation
    expandable = [node for node in edge if len(node) == 1]
    if not expandable:
      raise AssertionError(
        f"nonlinear edge {edge!r} needs an additional routing lift"
      )
    node = min(expandable, key=lambda item: singleton_clone_counts[item])
    singleton_clone_counts[node] += 2

  normalized_majorities = []
  for triple, weight in majorities:
    triple = tuple(int(bit) for bit in triple)
    if len(set(triple)) != 3 or any(
        bit < 0 or bit >= free_count for bit in triple
    ):
      raise ValueError("invalid majority triple")
    parts = minimum_even_power_split_parts(int(weight) % modulus, 0)
    normalized_majorities.append((triple, parts))

  # Find the smallest clone counts that admit a simultaneous routing of all
  # majority hyperedges with pair capacity two.  An even dyadic direction
  # can use two equal logical copies carrying weights w/2 and w/2, so clone
  # counts need not be odd.  This saves one routed coordinate at r=9 versus
  # the older w,top,top representation.  Three and five remain guarded next
  # rungs when a two-clone route is insufficient.
  majority_tiles = [
    (number, triple)
    for number, (triple, parts) in enumerate(normalized_majorities)
    for _tile in range(len(parts) // 2)
  ]
  active_bits = tuple(sorted({
    bit for _number, triple in majority_tiles for bit in triple
  }))

  def route_majorities(
      clone_counts: Sequence[int],
  ) -> tuple[tuple[tuple[int, int, int], ...], ...] | None:
    routes: list[list[tuple[int, int, int]]] = [
      [] for _item in normalized_majorities
    ]
    pair_uses: dict[tuple[int, int, int, int], int] = {}

    def visit(tile: int) -> bool:
      if tile == len(majority_tiles):
        return True
      number, triple = majority_tiles[tile]
      for route in itertools.product(*(
          range(clone_counts[bit]) for bit in triple
      )):
        edges = []
        valid = True
        for first, second in itertools.combinations(range(3), 2):
          first_bit, second_bit = triple[first], triple[second]
          first_clone, second_clone = route[first], route[second]
          if first_bit > second_bit:
            first_bit, second_bit = second_bit, first_bit
            first_clone, second_clone = second_clone, first_clone
          edge = (first_bit, first_clone, second_bit, second_clone)
          if pair_uses.get(edge, 0) >= 2:
            valid = False
            break
          edges.append(edge)
        if not valid:
          continue
        routes[number].append(route)
        for edge in edges:
          pair_uses[edge] = pair_uses.get(edge, 0) + 1
        if visit(tile + 1):
          return True
        for edge in edges:
          pair_uses[edge] -= 1
        routes[number].pop()
      return False

    if not visit(0):
      return None
    return tuple(tuple(group) for group in routes)

  majority_routes = tuple(() for _item in normalized_majorities)
  majority_clone_counts = [1] * free_count
  if majority_tiles:
    majority_routes = None
    # Test one-versus-two before the legacy one-versus-three ladder.  Iterate
    # by number of promoted logical inputs so the first route also minimizes
    # the number of added radix coordinates.
    for promoted_count in (2, 3):
      for expanded in range(len(active_bits) + 1):
        for chosen_tuple in itertools.combinations(
            reversed(range(len(active_bits))), expanded
        ):
          chosen = set(chosen_tuple)
          clone_counts = [1] * free_count
          for index, bit in enumerate(active_bits):
            clone_counts[bit] = promoted_count if index in chosen else 1
          routes = route_majorities(clone_counts)
          if routes is not None:
            majority_clone_counts = clone_counts
            majority_routes = routes
            break
        if majority_routes is not None:
          break
      if majority_routes is not None:
        break
    if majority_routes is None:
      for promoted in active_bits:
        clone_counts = [1] * free_count
        clone_counts[promoted] = 5
        routes = route_majorities(clone_counts)
        if routes is not None:
          majority_clone_counts = clone_counts
          majority_routes = routes
          break
  if majority_routes is None:
    raise AssertionError("failed to route the majority correction graph")
  normalized_majorities = [
    (triple, parts, routes)
    for (triple, parts), routes in zip(
      normalized_majorities, majority_routes
    )
  ]

  def congruent_clone_parts(
      weight: int, minimum_count: int
  ) -> tuple[int, ...]:
    count = max(1, minimum_count)
    weight = int(weight) % modulus
    if count % 2:
      parts = [weight]
    else:
      if weight % 2:
        raise ValueError("an odd dyadic direction cannot use two clones")
      parts = [weight // 2, weight // 2]
    while len(parts) < count:
      parts.extend((top, top))
    if any(part == 0 for part in parts) or sum(parts) % modulus != weight:
      raise ValueError("a singleton radix weight is zero")
    return tuple(parts)

  left_singleton_parts = tuple(
    congruent_clone_parts(weight, singleton_clone_counts[(bit,)])
    for bit, weight in enumerate(singleton_weights)
  )
  right_singleton_parts = tuple(
    congruent_clone_parts(weight, majority_clone_counts[bit])
    for bit, weight in enumerate(right_directions)
  )

  left_basis_list = [1]
  left_coordinates: dict[tuple[int, ...], tuple[int, ...]] = {}
  for bit, parts in enumerate(left_singleton_parts):
    start = len(left_basis_list)
    left_basis_list.extend(parts)
    left_coordinates[(bit,)] = tuple(range(start, start + len(parts)))
  for bits in node_keys:
    parts = monomial_parts[bits]
    start = len(left_basis_list)
    left_basis_list.extend(parts)
    left_coordinates[bits] = tuple(range(start, start + len(parts)))
  majority_coordinates = []
  for _triple, parts, _routes in normalized_majorities:
    start = len(left_basis_list)
    left_basis_list.extend(parts)
    majority_coordinates.append(tuple(range(start, start + len(parts))))
  left_basis = tuple(left_basis_list)

  right_basis_for_one = [1]
  right_local_coordinates = []
  for parts in right_singleton_parts:
    start = len(right_basis_for_one)
    right_basis_for_one.extend(parts)
    right_local_coordinates.append(tuple(range(start, start + len(parts))))
  right_basis = tuple(
    target * weight % modulus for weight in right_basis_for_one
  )
  problem = ExistentialModularMultiplicationProblem(
    modulus,
    target,
    left_basis,
    right_basis,
    _coverage_proved=not verify_by_enumeration,
  )
  right_offset = len(left_basis)
  right_coordinates = tuple(
    tuple(right_offset + index for index in coordinates)
    for coordinates in right_local_coordinates
  )
  linear = [0] * problem.n
  pairs: dict[tuple[int, int], int] = {}
  constant = 0

  def add_linear(index: int, value: int) -> None:
    linear[index] += value

  def add_pair(first: int, second: int, value: int) -> None:
    if first > second:
      first, second = second, first
    pairs[first, second] = pairs.get((first, second), 0) + value

  def fixed_one(index: int) -> None:
    nonlocal constant
    constant += 1
    add_linear(index, -1)

  def copy(first: int, second: int) -> None:
    add_linear(first, 1)
    add_linear(second, 1)
    add_pair(first, second, -2)

  def duplicated_and(
      first: int, second: int, outputs: tuple[int, int]
  ) -> None:
    add_pair(first, second, 1)
    for input_bit in (first, second):
      for output in outputs:
        add_pair(input_bit, output, -1)
    add_pair(outputs[0], outputs[1], -1)
    add_linear(outputs[0], 2)
    add_linear(outputs[1], 2)

  def duplicated_majority(
      inputs: tuple[int, int, int], outputs: tuple[int, int]
  ) -> None:
    for first, second in itertools.combinations(inputs, 2):
      add_pair(first, second, 1)
    for input_bit in inputs:
      for output in outputs:
        add_pair(input_bit, output, -1)
    add_pair(outputs[0], outputs[1], -1)
    add_linear(outputs[0], 2)
    add_linear(outputs[1], 2)

  fixed_one(0)
  fixed_one(right_offset)
  for bit in range(free_count):
    chain = left_coordinates[(bit,)] + right_coordinates[bit]
    for first, second in zip(chain, chain[1:]):
      copy(first, second)

  edge_routes: dict[
    tuple[tuple[int, ...], tuple[int, ...]],
    tuple[tuple[int, int], ...],
  ] = {}
  edge_cursors = {edge: 0 for edge in edge_multiplicity}
  for edge, multiplicity in edge_multiplicity.items():
    slots = tuple(
      pair
      for pair in itertools.product(
        range(len(left_coordinates[edge[0]])),
        range(len(left_coordinates[edge[1]])),
      )
      for _copy in range(2)
    )
    if len(slots) < multiplicity:
      raise AssertionError(f"insufficient pair-routing slots for {edge!r}")
    edge_routes[edge] = slots

  def routed_pair(
      first: tuple[int, ...], second: tuple[int, ...]
  ) -> tuple[int, int]:
    edge = tuple(sorted((first, second)))
    cursor = edge_cursors[edge]
    edge_cursors[edge] += 1
    first_clone, second_clone = edge_routes[edge][cursor]
    if edge != (first, second):
      first_clone, second_clone = second_clone, first_clone
    return (
      left_coordinates[first][first_clone],
      left_coordinates[second][second_clone],
    )

  for bits in node_keys:
    outputs = left_coordinates[bits]
    first_parent, second_parent = parents[bits]
    for tile in range(len(outputs) // 2):
      first_input, second_input = routed_pair(
        first_parent, second_parent
      )
      duplicated_and(
        first_input,
        second_input,
        (outputs[2 * tile], outputs[2 * tile + 1]),
      )

  for (triple, _parts, routes), outputs in zip(
      normalized_majorities, majority_coordinates
  ):
    for tile, route in enumerate(routes):
      inputs = [
        right_coordinates[bit][clone]
        for bit, clone in zip(triple, route)
      ]
      duplicated_majority(
        tuple(inputs), (outputs[2 * tile], outputs[2 * tile + 1])
      )

  maximum_coefficient = max(
    (abs(value) for value in (*linear, *pairs.values())),
    default=0,
  )
  if maximum_coefficient > 2:
    raise AssertionError(
      f"modulus-{modulus} inverse DAG exceeded max-Q=2"
    )
  coefficients = (
    _assemble_coefficients(problem.n, 0, linear, pairs, constant)
    if not sparse_output or verify_by_enumeration else ()
  )

  # Independent truth-table checks of both reusable local tiles.
  for x, y, z, w in itertools.product((0, 1), repeat=4):
    penalty = x * y - (x + y) * (z + w) - z * w + 2 * z + 2 * w
    valid = z == w == x * y
    if penalty < 0 or (penalty == 0) != valid:
      raise AssertionError("invalid duplicated-AND max-Q=2 penalty")
  for a, b, c, z, w in itertools.product((0, 1), repeat=5):
    penalty = (
      a * b + a * c + b * c
      - (a + b + c) * (z + w) - z * w + 2 * z + 2 * w
    )
    valid = z == w == int(a + b + c >= 2)
    if penalty < 0 or (penalty == 0) != valid:
      raise AssertionError("invalid duplicated-majority max-Q=2 penalty")

  witnesses = []
  if verify_by_enumeration:
    semantics = set()
    for mask in range(1 << free_count):
      free = tuple((mask >> bit) & 1 for bit in range(free_count))
      left_values = [1]
      for bit, parts in enumerate(left_singleton_parts):
        left_values.extend((free[bit],) * len(parts))
      for bits in node_keys:
        value = int(all(free[bit] for bit in bits))
        left_values.extend((value,) * len(monomial_parts[bits]))
      for triple, parts, _routes in normalized_majorities:
        value = int(sum(free[bit] for bit in triple) >= 2)
        left_values.extend((value,) * len(parts))
      right_values = [1]
      for bit, parts in enumerate(right_singleton_parts):
        right_values.extend((free[bit],) * len(parts))
      original = tuple(left_values + right_values)
      semantic = problem.residues(original)
      if semantic[0] * semantic[1] % modulus != target:
        raise AssertionError(
          f"modulus-{modulus} routed DAG decoded the wrong inverse"
        )
      if qubo_energy(coefficients, original, ()) != 0:
        raise AssertionError(
          f"modulus-{modulus} routed DAG witness has nonzero energy"
        )
      semantics.add(semantic)
      witnesses.append((semantic, original, ()))
    expected = {
      (value, target * pow(value, -1, modulus) % modulus)
      for value in range(1, modulus, 2)
    }
    if semantics != expected:
      raise AssertionError(
        f"modulus-{modulus} routed DAG misses a unit residue"
      )
  return problem, ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=() if sparse_output else coefficients,
    message=(
      "solver-free routed dyadic inverse AND/majority DAG with max-Q=2"
    ),
    zero_witnesses=tuple(witnesses),
    sparse_terms=(
      tuple(
        [(index, index, value)
         for index, value in enumerate(linear) if value]
        + [(first, second, value)
           for (first, second), value in sorted(pairs.items()) if value]
      )
      if sparse_output else ()
    ),
    sparse_constant=constant if sparse_output else 0,
  )


def _direct_power_of_two_unit_product_qubo_q2_r11(
    target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the routed dyadic max-Q-two leaf modulo 2048."""
  return _compose_routed_dyadic_inverse_dag_leaf(
    11,
    target,
    (682, 1228, 1592, 240, 992, 1984, 1920, 1792, 1536, 1024),
    (
      ((0, 1), 1344),
      ((0, 2), 1216),
      ((1, 2), 960),
      ((0, 1, 2), 1152),
      ((0, 3), 1664),
      ((1, 3), 1408),
      ((0, 1, 3), 256),
      ((2, 3), 1280),
      ((0, 2, 3), 512),
      ((1, 2, 3), 1024),
    ),
    (
      ((0, 2, 4), 512),
      ((0, 1, 6), 1024),
      ((0, 1, 5), 1536),
      ((0, 2, 5), 1024),
      ((0, 1, 4), 1792),
      ((1, 3, 4), 1024),
    ),
  )


def _direct_power_of_two_unit_product_qubo_q2_r12(
    target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the balanced-chart routed max-Q-two leaf modulo 4096."""
  directions = (
    2, 12, 8, 16, 32, 64,
    128, 256, 512, 1024, 2048,
  )
  singleton_weights, monomials, majorities = (
    _majority_optimized_inverse_dag_spec(12, directions)
  )
  return _compose_routed_dyadic_inverse_dag_leaf(
    12,
    target,
    singleton_weights,
    monomials,
    majorities,
    right_directions=directions,
  )


def _direct_power_of_two_unit_product_qubo_q2_compact_r9(
  target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the finite 22-variable trace-sector max-Q-two leaf modulo512."""
  from .sector_trace_inverse import sector_trace_512_disjoint

  target %= 512
  if target % 2 != 1:
    raise ValueError("target must be odd modulo the power of two")
  left, right, coefficients, rows = sector_trace_512_disjoint()
  right = tuple(target*w % 512 for w in right)
  problem = ExistentialModularMultiplicationProblem(512, target, left, right)
  encoding = ModularQuboEncoding(
    n=problem.n, nsubs=0, coefficients=coefficients,
    message="finite exact trace-sector relation cell, common-XOR and COPY lift; max-Q2",
    zero_witnesses=tuple((problem.residues(row), row, ()) for row in rows),
  )
  return problem, encoding


def _direct_power_of_two_unit_product_qubo_q2_routed_r9_legacy(
  target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Retain the older 27-variable routed construction as a research baseline."""
  return _compose_routed_dyadic_inverse_dag_leaf(
    9,
    target,
    (170, 204, 56, 240, 480, 448, 384, 256),
    (),
    (
      ((0, 1, 4), 256),
      ((0, 1, 3), 384),
      ((0, 1, 2), 448),
      ((0, 2, 3), 256),
    ),
  )


def _direct_power_of_two_unit_product_qubo_q2_compact_r10(
    target: int,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the compact routed max-Q-two leaf modulo 1024."""
  return _compose_routed_dyadic_inverse_dag_leaf(
    10,
    target,
    (682, 204, 568, 240, 992, 960, 896, 768, 512),
    (),
    (
      ((0, 2, 3), 256),
      ((0, 1, 3), 384),
      ((0, 1, 5), 512),
      ((0, 1, 4), 768),
      ((0, 1, 2), 960),
      ((0, 2, 4), 512),
    ),
  )


def _finite_inverse_dag_spec(
    exponent: int,
    directions: Sequence[int],
) -> tuple[
  tuple[int, ...],
  tuple[tuple[tuple[int, ...], int], ...],
]:
  """Return the exact inverse M\"obius DAG for a 2-adic affine chart.

  In a minimal-width chart, one direction at each valuation ``1, ..., r-1``
  supplies a triangular coordinate and bijects the Boolean cube with the odd
  residues modulo ``2**r``.  Additional even directions preserve coverage
  but create redundant representatives.  Unlike the sparse standard-binary
  formula, this routine materializes the finite truth table and is intended
  for chart discovery at moderate exponents.
  """
  modulus = 1 << exponent
  free_count = len(directions)
  directions = tuple(int(weight) % modulus for weight in directions)
  if free_count < exponent - 1:
    raise ValueError("the chart is too narrow to cover all odd residues")
  valuations = {
    (weight & -weight).bit_length() - 1
    for weight in directions if weight
  }
  if not set(range(1, exponent)) <= valuations:
    if exponent > 16:
      raise ValueError(
        "finite non-triangular chart verification is capped at 16 bits"
      )
    covered = _covered_residues(modulus, directions)
    if any(residue not in covered for residue in range(0, modulus, 2)):
      raise ValueError("chart directions do not cover every even residue")

  inverse_mobius = [
    pow(
      (
        1 + sum(
          directions[bit]
          for bit in range(free_count) if mask & (1 << bit)
        )
      ) % modulus,
      -1,
      modulus,
    )
    for mask in range(1 << free_count)
  ]
  for bit in range(free_count):
    coordinate = 1 << bit
    for mask in range(1 << free_count):
      if mask & coordinate:
        inverse_mobius[mask] = (
          inverse_mobius[mask]
          - inverse_mobius[mask ^ coordinate]
        ) % modulus

  singleton_weights = tuple(
    inverse_mobius[1 << bit] for bit in range(free_count)
  )
  monomials = tuple(
    (
      tuple(
        bit for bit in range(free_count) if mask & (1 << bit)
      ),
      weight,
    )
    for mask, weight in enumerate(inverse_mobius)
    if weight and mask.bit_count() >= 2
  )
  return singleton_weights, monomials


def _sparse_2adic_inverse_dag_spec(
    exponent: int,
    directions: Sequence[int],
) -> tuple[
  tuple[int, ...],
  tuple[tuple[tuple[int, ...], int], ...],
]:
  """Return an exact sparse inverse DAG for a valuation-ordered chart.

  A mixed finite difference of inversion is divisible by the product of its
  selected even directions.  Consequently a coefficient vanishes modulo
  ``2**r`` whenever the sum of their 2-adic valuations reaches ``r``.  One
  direction at each valuation therefore reduces exact support enumeration to
  distinct-part masks, without materializing the Boolean truth table.
  """
  modulus = 1 << exponent
  free_count = exponent - 1
  directions = tuple(int(weight) % modulus for weight in directions)
  if len(directions) != free_count:
    raise ValueError("the sparse chart must have exactly r - 1 directions")
  if any(
      not weight
      or (weight & -weight).bit_length() - 1 != bit + 1
      for bit, weight in enumerate(directions)
  ):
    raise ValueError(
      "sparse chart directions must be ordered by valuations 1 through r-1"
    )
  candidates: list[int] = []

  def add_candidates(
      next_weight: int, valuation: int, mask: int
  ) -> None:
    candidates.append(mask)
    for weight in range(next_weight, exponent - valuation):
      add_candidates(
        weight + 1,
        valuation + weight,
        mask | (1 << (weight - 1)),
      )

  add_candidates(1, 0, 0)
  inverse_values = {
    mask: pow(
      1 + sum(
        directions[bit]
        for bit in range(free_count) if mask & (1 << bit)
      ),
      -1,
      modulus,
    )
    for mask in candidates
  }
  inverse_mobius: dict[int, int] = {}
  for mask in candidates:
    degree = mask.bit_count()
    coefficient = 0
    subset = mask
    while True:
      coefficient += (
        -inverse_values[subset]
        if (degree - subset.bit_count()) & 1
        else inverse_values[subset]
      )
      if subset == 0:
        break
      subset = (subset - 1) & mask
    coefficient %= modulus
    if coefficient:
      inverse_mobius[mask] = coefficient

  singleton_weights = tuple(
    inverse_mobius[1 << bit] for bit in range(free_count)
  )
  monomials = tuple(
    (
      tuple(
        bit for bit in range(free_count) if mask & (1 << bit)
      ),
      weight,
    )
    for mask, weight in sorted(inverse_mobius.items())
    if mask.bit_count() >= 2
  )
  if any(weight & 1 for _bits, weight in monomials):
    raise AssertionError("a nonlinear inverse difference is unexpectedly odd")
  return singleton_weights, monomials


def _standard_binary_inverse_dag_spec(
    exponent: int,
) -> tuple[
  tuple[int, ...],
  tuple[tuple[tuple[int, ...], int], ...],
]:
  """Return the sparse standard-binary inverse M\"obius DAG specification."""
  return _sparse_2adic_inverse_dag_spec(
    exponent,
    tuple(1 << (bit + 1) for bit in range(exponent - 1)),
  )


def _majority_optimized_inverse_dag_spec(
    exponent: int,
    directions: Sequence[int] | None = None,
) -> tuple[
  tuple[int, ...],
  tuple[tuple[tuple[int, ...], int], ...],
  tuple[tuple[tuple[int, int, int], int], ...],
]:
  """Compress compatible quadratic/cubic inverse terms into majorities."""
  modulus = 1 << exponent
  if directions is None:
    free_count = exponent - 1
    singleton_weights, monomials = (
      _standard_binary_inverse_dag_spec(exponent)
    )
  else:
    free_count = len(directions)
    if free_count == exponent - 1:
      try:
        singleton_weights, monomials = _sparse_2adic_inverse_dag_spec(
          exponent, directions
        )
      except ValueError:
        singleton_weights, monomials = _finite_inverse_dag_spec(
          exponent, directions
        )
    else:
      singleton_weights, monomials = _finite_inverse_dag_spec(
        exponent, directions
      )
  residual = {0: 1}
  residual.update({
    1 << bit: weight for bit, weight in enumerate(singleton_weights)
  })
  residual.update({
    sum(1 << bit for bit in bits): weight for bits, weight in monomials
  })
  majorities = []
  used_majorities: set[tuple[int, int, int]] = set()

  def residual_is_downward_connected(candidate: Mapping[int, int]) -> bool:
    masks = set(candidate)
    for mask in masks:
      if mask.bit_count() < 3:
        continue
      if not any(
          mask ^ (1 << bit) in masks
          for bit in range(free_count) if mask & (1 << bit)
      ):
        return False
    return True

  while True:
    best: tuple[
      int, tuple[int, int, int], int, dict[int, int]
    ] | None = None
    for bit_indices in itertools.combinations(range(free_count), 3):
      bits = tuple(1 << bit for bit in bit_indices)
      if bits in used_majorities:
        continue
      pair_masks = tuple(
        first | second
        for first, second in itertools.combinations(bits, 2)
      )
      triple_mask = bits[0] | bits[1] | bits[2]
      weights = {residual.get(pair, 0) for pair in pair_masks}
      triple = residual.get(triple_mask, 0)
      if triple % 2 == 0:
        half = (-triple // 2) % (modulus // 2)
        weights.update((half, half + modulus // 2))
      for weight in sorted(weights - {0}):
        candidate = dict(residual)
        for mask, coefficient in (
            *((pair, 1) for pair in pair_masks),
            (triple_mask, -2),
        ):
          value = (
            candidate.get(mask, 0) - weight * coefficient
          ) % modulus
          if value:
            candidate[mask] = value
          else:
            candidate.pop(mask, None)
        saving = len(residual) - len(candidate) - 1
        if saving <= 0 or not residual_is_downward_connected(candidate):
          continue
        choice = (saving, bits, weight, candidate)
        if best is None or choice[:3] > best[:3]:
          best = choice
    if best is None:
      break
    _saving, bits, weight, residual = best
    majorities.append((
      tuple(bit.bit_length() - 1 for bit in bits), weight
    ))
    used_majorities.add(bits)

  optimized_singletons = tuple(
    residual[1 << bit] for bit in range(free_count)
  )
  optimized_monomials = tuple(
    (
      tuple(
        bit for bit in range(free_count) if mask & (1 << bit)
      ),
      weight,
    )
    for mask, weight in sorted(residual.items())
    if mask.bit_count() >= 2
  )
  return optimized_singletons, optimized_monomials, tuple(majorities)


def _direct_power_of_two_unit_product_qubo_q2_standard_dag(
    exponent: int,
    target: int,
    *,
    sparse_output: bool = False,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Construct the lifted balanced coefficient-two DAG for r >= 13."""
  base_thirteen = (
    2566, 2092, 8, 16, 32, 64,
    128, 256, 512, 1024, 2048, 4096,
  )
  base_fifteen = (
    2566, 2092, 28184, 27248, 32, 64, 128,
    256, 512, 1024, 2048, 4096, 8192, 16384,
  )
  if exponent == 14:
    directions = (
      8230, 4, 8, 16, 32, 64, 128,
      256, 512, 1024, 2048, 4096, 8192,
    )
  elif exponent in {*range(15, 20), *range(22, 41)}:
    directions = base_fifteen + tuple(
      1 << valuation for valuation in range(15, exponent)
    )
  else:
    directions = base_thirteen + tuple(
      1 << valuation for valuation in range(13, exponent)
    )
  singleton_weights, monomials, majorities = (
    _majority_optimized_inverse_dag_spec(exponent, directions)
  )
  return _compose_routed_dyadic_inverse_dag_leaf(
    exponent,
    target,
    singleton_weights,
    monomials,
    majorities,
    right_directions=directions,
    # Width fourteen has only 8,192 odd chart points and is still a useful
    # exact discovery rung for the range-safe factoring filter.  Wider
    # leaves retain the symbolic coverage proof and sparse serialization.
    verify_by_enumeration=exponent <= 14,
    sparse_output=sparse_output,
  )


def direct_one_hot_modular_multiplication_qubo(
    modulus: int, target: int
) -> ModularQuboEncoding:
  """Return a universal no-auxiliary one-hot multiplication QUBO.

  The original variables are ``left[0:modulus], right[0:modulus]``.  This is a
  direct baseline with ``2*modulus`` variables, not the compact logarithmic
  representation sought by the synthesis routine.
  """
  if modulus < 2:
    raise ValueError("modulus must be at least two")
  target %= modulus
  n = 2 * modulus
  linear = [-1] * n
  pairs: dict[tuple[int, int], int] = {}
  for offset in (0, modulus):
    for first in range(modulus):
      for second in range(first + 1, modulus):
        pairs[(offset + first, offset + second)] = 2
  for left in range(modulus):
    for right in range(modulus):
      if left * right % modulus != target:
        pairs[(left, modulus + right)] = 1
  return ModularQuboEncoding(
    n=n,
    nsubs=0,
    coefficients=_assemble_coefficients(n, 0, linear, pairs, 2),
    message="direct one-hot fixed modular multiplication",
  )


def _is_prime(value: int) -> bool:
  if value < 2:
    return False
  if value % 2 == 0:
    return value == 2
  return all(value % divisor for divisor in range(3, math.isqrt(value) + 1, 2))


def direct_prime_zero_product_qubo(
    modulus: int,
    left_basis: Sequence[int],
    right_basis: Sequence[int],
) -> ModularQuboEncoding:
  """Construct ``sum(left_bits) * sum(right_bits)`` for prime modulus.

  Over a prime field, ``X*Y == 0`` iff one operand is zero.  The all-zero bit
  string represents residue zero for every positive subset-sum basis, so the
  existential codebook relation has this direct no-auxiliary QUBO regardless
  of duplicate or wrapped residue representations.
  """
  if not _is_prime(modulus):
    raise ValueError("the zero-product construction requires a prime modulus")
  problem = ExistentialModularMultiplicationProblem(
    modulus, 0, tuple(left_basis), tuple(right_basis)
  )
  split = len(left_basis)
  linear = [0] * problem.n
  pairs = {
    (left, split + right): 1
    for left in range(split)
    for right in range(len(right_basis))
  }
  coefficients = _assemble_coefficients(
    problem.n, 0, linear, pairs, 0
  )

  def one_word_per_residue(
      basis: Sequence[int],
  ) -> dict[int, tuple[int, ...]]:
    representatives = {0: ()}
    for weight in basis:
      extended = {
        residue: bits + (0,)
        for residue, bits in representatives.items()
      }
      for residue, bits in representatives.items():
        extended.setdefault(
          (residue + weight) % modulus, bits + (1,)
        )
      representatives = extended
    if len(representatives) != modulus:
      raise AssertionError("prime-zero radix lost residue coverage")
    return representatives

  left_words = one_word_per_residue(left_basis)
  right_words = one_word_per_residue(right_basis)
  left_zero = (0,) * len(left_basis)
  right_zero = (0,) * len(right_basis)
  witnesses = []
  for right in range(modulus):
    original = left_zero + right_words[right]
    witnesses.append(((0, right), original, ()))
  for left in range(1, modulus):
    original = left_words[left] + right_zero
    witnesses.append(((left, 0), original, ()))
  if any(
      not problem.is_valid(original)
      or qubo_energy(coefficients, original, ()) != 0
      for _semantic, original, _auxiliary in witnesses
  ):
    raise AssertionError("invalid prime-zero witness")
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=coefficients,
    message="verified algebraically; direct prime-field zero product",
    zero_witnesses=tuple(witnesses),
  )


def verify_existential_modular_multiplication_qubo(
    problem: (
      ExistentialModularMultiplicationProblem
      | ExistentialModularSquareProblem
    ),
    coefficients: Sequence[int | float],
    auxiliary_bits: int,
    *,
    tolerance: float = 1e-7,
) -> tuple[bool, str, tuple[
    tuple[tuple[int, int], tuple[int, ...], tuple[int, ...]], ...
  ]]:
  """Verify nonnegativity, invalid-row separation, and semantic coverage."""
  expected = _coefficient_count(problem.n, auxiliary_bits)
  if len(coefficients) != expected:
    return False, f"expected {expected} coefficients", ()
  groups = problem.semantic_groups()
  zero_witnesses: dict[
    tuple[int, int], tuple[tuple[int, ...], tuple[int, ...]]
  ] = {}
  for original in itertools.product((0, 1), repeat=problem.n):
    semantic = problem.residues(original)
    valid = semantic in groups
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits):
      energy = qubo_energy(coefficients, original, auxiliary)
      if energy < -tolerance:
        return False, "negative QUBO energy", ()
      if not valid and energy < 1 - tolerance:
        return False, "an invalid semantic row is not separated", ()
      if valid and abs(energy) <= tolerance and semantic not in zero_witnesses:
        zero_witnesses[semantic] = (original, auxiliary)
  missing = set(groups) - set(zero_witnesses)
  if missing:
    return False, f"missing zero witnesses for {sorted(missing)}", ()
  witnesses = tuple(
    (semantic, *zero_witnesses[semantic]) for semantic in sorted(zero_witnesses)
  )
  return True, "verified", witnesses


def verify_affine_modular_multiplication_qubo(
    problem: AffineModularMultiplicationProblem,
    coefficients: Sequence[int | float],
    auxiliary_bits: int = 0,
    *,
    tolerance: float = 1e-7,
) -> tuple[bool, str, tuple[
    tuple[tuple[int, int], tuple[int, ...], tuple[int, ...]], ...
  ]]:
  """Exhaustively verify an affine-radix modular product QUBO."""
  expected = _coefficient_count(problem.n, auxiliary_bits)
  if len(coefficients) != expected:
    return False, f"expected {expected} coefficients", ()
  if math.gcd(problem.target, problem.modulus) != 1:
    return False, "the affine verifier currently requires a unit target", ()
  required = {
    (left, problem.target * pow(left, -1, problem.modulus) % problem.modulus)
    for left in range(problem.modulus)
    if math.gcd(left, problem.modulus) == 1
  }
  zero_witnesses = {}
  for original in itertools.product((0, 1), repeat=problem.n):
    semantic = problem.residues(original)
    valid = semantic in required
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits):
      energy = qubo_energy(coefficients, original, auxiliary)
      if energy < -tolerance:
        return False, "negative QUBO energy", ()
      if not valid and energy < 1 - tolerance:
        return False, "an invalid semantic row is not separated", ()
      if valid and abs(energy) <= tolerance:
        zero_witnesses.setdefault(semantic, (original, auxiliary))
  missing = required - set(zero_witnesses)
  if missing:
    return False, f"missing {len(missing)} unit inverse witnesses", ()
  witnesses = tuple(
    (semantic, *zero_witnesses[semantic]) for semantic in sorted(required)
  )
  return True, "verified", witnesses


def exact_modular_qubo_farkas_certificate(
    problem: ExistentialModularMultiplicationProblem,
    zero_rows: Sequence[
      tuple[Sequence[int | bool], Sequence[int | bool]]
    ],
    *,
    auxiliary_bits: int = 0,
    tolerance: float = 1e-9,
) -> ModularFarkasCertificate | None:
  """Return an exact Farkas proof that proposed zero rows are impossible.

  The universal constraints are ``Q(row) >= 0`` on semantically valid rows
  and ``Q(row) >= 1`` on invalid rows.  Proposed witnesses additionally impose
  ``Q(zero) == 0``.  A returned certificate is an exact rational identity
  whose nonnegative lower-row weights have strictly positive total margin.
  """
  if auxiliary_bits < 0:
    raise ValueError("auxiliary_bits must be nonnegative")
  try:
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import bmat, csr_array
  except ImportError as error:
    raise RuntimeError("SciPy is required for Farkas extraction") from error

  lifted = tuple(
    (tuple(original), tuple(auxiliary))
    for original in itertools.product((0, 1), repeat=problem.n)
    for auxiliary in itertools.product((0, 1), repeat=auxiliary_bits)
  )
  normalized_zeros = tuple(
    (tuple(int(bit) for bit in original),
     tuple(int(bit) for bit in auxiliary))
    for original, auxiliary in zero_rows
  )
  if any(len(original) != problem.n for original, _auxiliary in normalized_zeros):
    raise ValueError("a zero row has the wrong original-variable width")
  if any(len(auxiliary) != auxiliary_bits
         for _original, auxiliary in normalized_zeros):
    raise ValueError("a zero row has the wrong auxiliary-variable width")
  if any(not problem.is_valid(original)
         for original, _auxiliary in normalized_zeros):
    raise ValueError("a proposed zero row is semantically invalid")

  features = np.asarray([
    _features(original, auxiliary) for original, auxiliary in lifted
  ], dtype=float)
  zero_features = np.asarray([
    _features(original, auxiliary)
    for original, auxiliary in normalized_zeros
  ], dtype=float)
  margin = np.asarray([
    0.0 if problem.is_valid(original) else 1.0
    for original, _auxiliary in lifted
  ])
  row_count, feature_count = features.shape
  zero_count = len(normalized_zeros)
  if zero_count == 0:
    return None
  equality = bmat([
    [csr_array(features).T, csr_array(zero_features).T,
     -csr_array(zero_features).T],
    [csr_array(margin.reshape(1, -1)), None, None],
  ], format="csc")
  numerical = linprog(
    np.concatenate((
      np.full(row_count, 1e-7),
      np.ones(2 * zero_count),
    )),
    A_eq=equality,
    b_eq=np.concatenate((np.zeros(feature_count), (1.0,))),
    bounds=(0.0, None),
    method="highs",
  )
  if numerical.status == 2:
    return None
  if numerical.x is None:
    raise RuntimeError(f"Farkas extraction failed: {numerical.message}")

  lower = numerical.x[:row_count]
  signed_zero = (
    numerical.x[row_count:row_count + zero_count]
    - numerical.x[row_count + zero_count:]
  )
  active: list[tuple[str, int, float]] = [
    ("lower", row, float(value))
    for row, value in enumerate(lower) if value > tolerance
  ] + [
    ("zero", row, float(value))
    for row, value in enumerate(signed_zero) if abs(value) > tolerance
  ]
  if not active:
    return None

  count = len(active)
  normalization = max(range(count), key=lambda index: abs(active[index][2]))
  equations = []
  for column in range(feature_count):
    equation = []
    for kind, row, _approximate in active:
      source = features if kind == "lower" else zero_features
      equation.append(Fraction(int(source[row, column])))
    equation.append(Fraction(0))
    equations.append(equation)
  normalized = [Fraction(0)] * (count + 1)
  normalized[normalization] = Fraction(1)
  normalized[-1] = Fraction(1)
  equations.append(normalized)

  pivot_row = 0
  pivots = []
  for column in range(count):
    selected = next((
      row for row in range(pivot_row, len(equations))
      if equations[row][column]
    ), None)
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
          for value, basis in zip(equations[row], equations[pivot_row])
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
  if any(weight < 0 for weight, active_row in zip(weights, active)
         if active_row[0] == "lower"):
    weights = [-weight for weight in weights]
  if any(weight < 0 for weight, active_row in zip(weights, active)
         if active_row[0] == "lower"):
    return None

  moments = [Fraction(0)] * feature_count
  contradiction = Fraction(0)
  certified_lower = []
  certified_zero = []
  for weight, (kind, row, _approximate) in zip(weights, active):
    if not weight:
      continue
    source = features if kind == "lower" else zero_features
    for column, feature in enumerate(source[row]):
      moments[column] += weight * int(feature)
    if kind == "lower":
      contradiction += weight * int(margin[row])
      certified_lower.append((*lifted[row], weight))
    else:
      certified_zero.append((*normalized_zeros[row], weight))
  if any(moments) or contradiction <= 0:
    return None
  return ModularFarkasCertificate(
    tuple(certified_lower),
    tuple(certified_zero),
    contradiction,
  )


def _synthesize_zero_auxiliary_modular_qubo_gurobi(
    problem: (
      ExistentialModularMultiplicationProblem
      | ExistentialModularSquareProblem
    ),
    *,
    coefficient_bound: int,
    timeout: float | None,
    minimize_l1: bool,
    verbose: bool,
    seed: int,
    threads: int,
    nodefile_start_gb: float,
    soft_memory_limit_gb: float,
    selector_formulation: str,
    initial_coefficients: Sequence[int | float] | None,
    initial_zero_witnesses: Sequence[
      tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ] | None,
    integer_coefficients: bool,
    lp_prefilter: bool,
    relaxation_timeout: float | None,
    candidate_codebook: Mapping[
      tuple[int, int], Sequence[Sequence[int]]
    ] | None,
) -> ModularQuboEncoding:
  """Vectorized direct ILP for the high-throughput aux=0 case."""
  try:
    import gurobipy as gp
    import numpy as np
    from scipy.sparse import coo_array
  except ImportError as error:
    raise RuntimeError(
      "Gurobi, NumPy, and SciPy are required for direct modular synthesis"
    ) from error

  row_count = 1 << problem.n
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  feature_count = _coefficient_count(problem.n, 0)
  features = np.empty((row_count, feature_count), dtype=np.int8)
  features[:, :problem.n] = bits
  column = problem.n
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      features[:, column] = bits[:, first] * bits[:, second]
      column += 1
  features[:, column] = 1
  if isinstance(problem, ExistentialModularSquareProblem):
    split = len(problem.input_basis)
    left = (
      bits[:, :split]
      @ np.asarray(problem.input_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      bits[:, split:]
      @ np.asarray(problem.output_basis, dtype=np.int64)
    ) % problem.modulus
    valid = left * left % problem.modulus == right
  else:
    split = len(problem.left_basis)
    left = (
      bits[:, :split]
      @ np.asarray(problem.left_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      bits[:, split:]
      @ np.asarray(problem.right_basis, dtype=np.int64)
    ) % problem.modulus
    valid = left * right % problem.modulus == problem.target
  if candidate_codebook is None:
    valid_rows = np.flatnonzero(valid)
    semantics = tuple(zip(
      left[valid_rows].tolist(), right[valid_rows].tolist()
    ))
  else:
    groups = problem.semantic_groups()
    if set(candidate_codebook) != set(groups):
      raise ValueError(
        "candidate codebook must contain every valid semantic group"
      )
    chosen_rows = []
    chosen_semantics = []
    for semantic in sorted(groups):
      candidates = tuple(sorted({
        tuple(map(int, original))
        for original in candidate_codebook[semantic]
      }))
      if not candidates:
        raise ValueError(f"empty candidate group for {semantic}")
      if any(original not in groups[semantic] for original in candidates):
        raise ValueError(f"invalid candidate representative for {semantic}")
      for original in candidates:
        chosen_rows.append(sum(
          bit << (problem.n - 1 - index)
          for index, bit in enumerate(original)
        ))
        chosen_semantics.append(semantic)
    valid_rows = np.asarray(chosen_rows, dtype=int)
    semantics = tuple(chosen_semantics)
  group_names = tuple(sorted(set(semantics)))
  group_for_semantic = {
    semantic: index for index, semantic in enumerate(group_names)
  }
  group_rows = np.asarray([
    group_for_semantic[semantic] for semantic in semantics
  ], dtype=int)
  group_columns = np.arange(len(valid_rows), dtype=int)
  group_matrix = coo_array(
    (
      np.ones(len(valid_rows), dtype=np.int8),
      (group_rows, group_columns),
    ),
    shape=(len(group_names), len(valid_rows)),
  ).tocsr()

  model = gp.Model("direct_zero_auxiliary_modular_qubo")
  model.Params.OutputFlag = int(verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.NodefileStart = nodefile_start_gb
  model.Params.SoftMemLimit = soft_memory_limit_gb
  if timeout is not None:
    model.Params.TimeLimit = max(0.0, timeout)
  coefficients = model.addMVar(
    feature_count,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=(
      gp.GRB.INTEGER if integer_coefficients else gp.GRB.CONTINUOUS
    ),
    name="coefficient",
  )
  if initial_coefficients is not None:
    if len(initial_coefficients) != feature_count:
      raise ValueError(
        f"expected {feature_count} initial coefficients"
      )
    coefficients.Start = np.asarray(initial_coefficients, dtype=float)
  model.addMConstr(
    features.astype(float),
    coefficients,
    gp.GRB.GREATER_EQUAL,
    (~valid).astype(float),
    name="global",
  )
  selectors = model.addMVar(
    len(valid_rows), vtype=gp.GRB.BINARY, name="zero"
  )
  initial_selected = {
    tuple(map(int, original))
    for _semantic, original, auxiliary in (
      initial_zero_witnesses or ()
    )
    if not auxiliary
  }
  if initial_selected:
    selectors.Start = np.asarray([
      float(tuple(map(int, bits[row])) in initial_selected)
      for row in valid_rows
    ])
  if selector_formulation == "indicator":
    coefficient_variables = [
      coefficients[index].item() for index in range(feature_count)
    ]
    for position, row in enumerate(valid_rows):
      model.addGenConstrIndicator(
        selectors[position].item(),
        True,
        gp.LinExpr(features[row].tolist(), coefficient_variables),
        gp.GRB.EQUAL,
        0.0,
        name=f"selected_zero_{position}",
      )
  else:
    big_m = coefficient_bound * feature_count + 1
    model.addConstr(
      features[valid_rows].astype(float) @ coefficients
      <= big_m * (1 - selectors),
      name="selected_zero",
    )
  model.addMConstr(
    group_matrix,
    selectors,
    gp.GRB.EQUAL,
    np.ones(len(group_names)),
    name="one_zero_per_semantic",
  )
  if minimize_l1:
    absolute = model.addMVar(
      feature_count, lb=0, ub=coefficient_bound, name="absolute"
    )
    model.addConstr(absolute >= coefficients)
    model.addConstr(absolute >= -coefficients)
    model.setObjective(absolute.sum(), gp.GRB.MINIMIZE)
  else:
    model.setObjective(0.0)

  if lp_prefilter:
    if selector_formulation != "big-m":
      model.dispose()
      raise ValueError("LP prefilter requires the big-m selector formulation")
    model.update()
    relaxed = model.relax()
    relaxed.Params.OutputFlag = int(verbose)
    relaxed.Params.Threads = threads
    if relaxation_timeout is not None:
      relaxed.Params.TimeLimit = max(0.0, relaxation_timeout)
    relaxed.optimize()
    relaxation_status = relaxed.Status
    relaxed.dispose()
    if relaxation_status == gp.GRB.INFEASIBLE:
      model.dispose()
      return ModularQuboEncoding(
        n=problem.n,
        nsubs=0,
        coefficients=(),
        status="relaxation_unsat_within_bound",
        message=(
          "continuous relaxation proves no QUBO exists inside the "
          "requested coefficient bound"
        ),
      )
  model.optimize()
  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.INFEASIBLE: "unsat_within_bound",
    gp.GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if model.SolCount == 0:
    model.dispose()
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=0,
      coefficients=(),
      status=status,
      message="no feasible QUBO found within the requested limits",
    )
  raw_result = tuple(map(float, coefficients.X.tolist()))
  result = (
    tuple(int(round(value)) for value in raw_result)
    if integer_coefficients
    else _primitive_integer_coefficients(raw_result)
  )
  model.dispose()
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, result, 0)
  )
  if not verified:
    raise AssertionError(f"Gurobi returned an invalid QUBO: {message}")
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=result,
    status="sat" if status == "sat" else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )


def direct_power_of_two_unit_product_qubo_q2_chart(
    exponent: int,
    directions: Sequence[int],
    target: int = 1,
    *,
    verify_by_enumeration: bool = True,
) -> tuple[ExistentialModularMultiplicationProblem, ModularQuboEncoding]:
  """Compile an exact max-Q-two leaf from an arbitrary covering chart.

  ``directions`` may be non-dyadic and wider than ``exponent - 1``.  Every
  direction must be nonzero and even, and their subset sums must cover every
  even residue modulo ``2**exponent``.  Thus ``1 + sum(d_i*a_i)`` covers all
  odd units, possibly with redundant representatives.  The inverse M\"obius
  expansion is compressed by exact majority substitutions and passed through
  the duplicated-output coefficient-two router.

  Exhaustive coverage checking for non-triangular charts is currently capped
  at exponent sixteen.  Valuation-ordered triangular charts retain the sparse
  certificate and may be larger.
  """
  if exponent < 2:
    raise ValueError("exponent must be at least two")
  directions = tuple(int(weight) % (1 << exponent) for weight in directions)
  if any(not weight or weight & 1 for weight in directions):
    raise ValueError("chart directions must be nonzero and even")
  singleton_weights, monomials, majorities = (
    _majority_optimized_inverse_dag_spec(exponent, directions)
  )
  return _compose_routed_dyadic_inverse_dag_leaf(
    exponent,
    target,
    singleton_weights,
    monomials,
    majorities,
    right_directions=directions,
    verify_by_enumeration=verify_by_enumeration,
  )


def _synthesize_zero_auxiliary_modular_qubo_energy_gurobi(
    problem: (
      ExistentialModularMultiplicationProblem
      | ExistentialModularSquareProblem
    ),
    *,
    coefficient_bound: int,
    timeout: float | None,
    verbose: bool,
    seed: int,
    threads: int,
    nodefile_start_gb: float,
    soft_memory_limit_gb: float,
    initial_coefficients: Sequence[int | float] | None,
    initial_zero_witnesses: Sequence[
      tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ] | None,
) -> ModularQuboEncoding:
  """Exact extended aux=0 ILP using integer truth-table energies.

  This is a native-Gurobi version of the historical direct ILP.  One sparse
  third-difference equation for every Boolean subset of size at least three
  forces the energy table to be exactly quadratic.
  """
  try:
    import gurobipy as gp
    import numpy as np
    from scipy.sparse import coo_array
  except ImportError as error:
    raise RuntimeError(
      "Gurobi, NumPy, and SciPy are required for direct modular synthesis"
    ) from error

  row_count = 1 << problem.n
  raw = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(problem.n - 1, -1, -1, dtype=np.uint64)
  bits = ((raw[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  if isinstance(problem, ExistentialModularSquareProblem):
    split = len(problem.input_basis)
    left = (
      bits[:, :split]
      @ np.asarray(problem.input_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      bits[:, split:]
      @ np.asarray(problem.output_basis, dtype=np.int64)
    ) % problem.modulus
    valid = left * left % problem.modulus == right
  else:
    split = len(problem.left_basis)
    left = (
      bits[:, :split]
      @ np.asarray(problem.left_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      bits[:, split:]
      @ np.asarray(problem.right_basis, dtype=np.int64)
    ) % problem.modulus
    valid = left * right % problem.modulus == problem.target

  feature_count = _coefficient_count(problem.n, 0)
  equation_count = row_count - feature_count
  matrix_rows = np.empty(equation_count * 8, dtype=np.int32)
  matrix_columns = np.empty(equation_count * 8, dtype=np.int32)
  matrix_values = np.empty(equation_count * 8, dtype=np.int8)
  equation = 0
  for mask in range(row_count):
    if mask.bit_count() < 3:
      continue
    selected = []
    remaining = mask
    while len(selected) < 3:
      bit = remaining & -remaining
      selected.append(bit)
      remaining ^= bit
    first, second, third = selected
    columns = (
      remaining,
      remaining | first,
      remaining | second,
      remaining | third,
      remaining | first | second,
      remaining | first | third,
      remaining | second | third,
      mask,
    )
    start = equation * 8
    matrix_rows[start:start + 8] = equation
    matrix_columns[start:start + 8] = columns
    matrix_values[start:start + 8] = (1, -1, -1, -1, 1, 1, 1, -1)
    equation += 1
  if equation != equation_count:
    raise AssertionError("incorrect Möbius constraint count")
  mobius = coo_array(
    (matrix_values, (matrix_rows, matrix_columns)),
    shape=(equation_count, row_count),
  ).tocsr()

  valid_rows = np.flatnonzero(valid)
  semantics = tuple(zip(
    left[valid_rows].tolist(), right[valid_rows].tolist()
  ))
  group_names = tuple(sorted(set(semantics)))
  group_for_semantic = {
    semantic: index for index, semantic in enumerate(group_names)
  }
  group_rows = np.asarray([
    group_for_semantic[semantic] for semantic in semantics
  ], dtype=np.int32)
  group_columns = np.arange(len(valid_rows), dtype=np.int32)
  group_matrix = coo_array(
    (
      np.ones(len(valid_rows), dtype=np.int8),
      (group_rows, group_columns),
    ),
    shape=(len(group_names), len(valid_rows)),
  ).tocsr()

  model = gp.Model("direct_zero_auxiliary_modular_qubo_energy")
  model.Params.OutputFlag = int(verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.NodefileStart = nodefile_start_gb
  model.Params.SoftMemLimit = soft_memory_limit_gb
  if timeout is not None:
    model.Params.TimeLimit = max(0.0, timeout)
  maximum_energy = coefficient_bound * feature_count
  energies = model.addMVar(
    row_count,
    lb=(~valid).astype(float),
    ub=maximum_energy,
    vtype=gp.GRB.INTEGER,
    name="energy",
  )
  model.addMConstr(
    mobius,
    energies,
    gp.GRB.EQUAL,
    np.zeros(equation_count),
    name="quadratic_mobius",
  )

  # Bound the constant, linear, and pair coefficients recovered from the
  # energy table.  Assignment indices use the first problem variable as MSB.
  model.addConstr(energies[0] <= coefficient_bound)
  singleton_rows = [
    1 << (problem.n - 1 - index) for index in range(problem.n)
  ]
  for row in singleton_rows:
    coefficient = energies[row] - energies[0]
    model.addConstr(coefficient >= -coefficient_bound)
    model.addConstr(coefficient <= coefficient_bound)
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      pair = singleton_rows[first] | singleton_rows[second]
      coefficient = (
        energies[pair]
        - energies[singleton_rows[first]]
        - energies[singleton_rows[second]]
        + energies[0]
      )
      model.addConstr(coefficient >= -coefficient_bound)
      model.addConstr(coefficient <= coefficient_bound)

  selectors = model.addMVar(
    len(valid_rows), vtype=gp.GRB.BINARY, name="zero"
  )
  for position, row in enumerate(valid_rows):
    model.addGenConstrIndicator(
      selectors[position].item(),
      True,
      energies[int(row)].item(),
      gp.GRB.EQUAL,
      0.0,
      name=f"selected_zero_{position}",
    )
  model.addMConstr(
    group_matrix,
    selectors,
    gp.GRB.EQUAL,
    np.ones(len(group_names)),
    name="one_zero_per_semantic",
  )

  initial_selected = {
    tuple(map(int, original))
    for _semantic, original, auxiliary in (
      initial_zero_witnesses or ()
    )
    if not auxiliary
  }
  if initial_selected:
    selectors.Start = np.asarray([
      float(tuple(map(int, bits[row])) in initial_selected)
      for row in valid_rows
    ])
  if initial_coefficients is not None:
    if len(initial_coefficients) != feature_count:
      raise ValueError(
        f"expected {feature_count} initial coefficients"
      )
    features = np.empty((row_count, feature_count), dtype=np.int8)
    features[:, :problem.n] = bits
    column = problem.n
    for first in range(problem.n):
      for second in range(first + 1, problem.n):
        features[:, column] = bits[:, first] * bits[:, second]
        column += 1
    features[:, column] = 1
    initial_energy = (
      features.astype(float)
      @ np.asarray(initial_coefficients, dtype=float)
    )
    if (
        np.all(initial_energy >= (~valid).astype(float) - 1e-7)
        and np.all(initial_energy <= maximum_energy + 1e-7)
    ):
      energies.Start = initial_energy

  model.setObjective(0.0)
  model.optimize()
  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.INFEASIBLE: "unsat_within_bound",
    gp.GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if model.SolCount == 0:
    model.dispose()
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=0,
      coefficients=(),
      status=status,
      message="no feasible QUBO found within the requested limits",
    )

  energy = energies.X
  result = [int(round(energy[row] - energy[0]))
            for row in singleton_rows]
  for first in range(problem.n):
    for second in range(first + 1, problem.n):
      pair = singleton_rows[first] | singleton_rows[second]
      result.append(int(round(
        energy[pair]
        - energy[singleton_rows[first]]
        - energy[singleton_rows[second]]
        + energy[0]
      )))
  result.append(int(round(energy[0])))
  result = tuple(result)
  model.dispose()
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(problem, result, 0)
  )
  if not verified:
    raise AssertionError(f"Gurobi returned an invalid QUBO: {message}")
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=result,
    status="sat" if status == "sat" else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )


def synthesize_existential_modular_multiplication_qubo(
    problem: (
      ExistentialModularMultiplicationProblem
      | ExistentialModularSquareProblem
    ),
    auxiliary_bits: int,
    *,
    coefficient_bound: int = 64,
    timeout: float | None = None,
    minimize_l1: bool = False,
    verbose: bool = False,
    seed: int = 0,
    fixed_codebook: Mapping[tuple[int, int], Sequence[int]] | None = None,
    fixed_auxiliary_codebook: (
      Mapping[tuple[int, int], Sequence[int]] | None
    ) = None,
    threads: int = 4,
    nodefile_start_gb: float = 0.5,
    soft_memory_limit_gb: float = 2.0,
    selector_formulation: str = "indicator",
    initial_coefficients: Sequence[int | float] | None = None,
    initial_zero_witnesses: Sequence[
      tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ] | None = None,
    integer_coefficients: bool = True,
    lp_prefilter: bool = False,
    relaxation_timeout: float | None = None,
    candidate_codebook: Mapping[
      tuple[int, int], Sequence[Sequence[int]]
    ] | None = None,
) -> ModularQuboEncoding:
  """Synthesize the compact existential-codebook QUBO with Gurobi.

  This is a clean reference MILP, intended for pattern discovery rather than
  as the eventual scalable construction.  It never turns a failed polishing
  solve into a Python indexing error, and every returned result is verified by
  complete enumeration.
  """
  if auxiliary_bits < 0:
    raise ValueError("auxiliary_bits must be nonnegative")
  if coefficient_bound < 1:
    raise ValueError("coefficient_bound must be positive")
  if threads < 1:
    raise ValueError("threads must be positive")
  if nodefile_start_gb <= 0:
    raise ValueError("nodefile_start_gb must be positive")
  if soft_memory_limit_gb <= 0:
    raise ValueError("soft_memory_limit_gb must be positive")
  if selector_formulation not in {
      "indicator", "big-m", "mobius-energy"
  }:
    raise ValueError(
      "selector formulation must be indicator, big-m, or mobius-energy"
    )
  if relaxation_timeout is not None and relaxation_timeout <= 0:
    raise ValueError("relaxation timeout must be positive")
  if candidate_codebook is not None and auxiliary_bits != 0:
    raise ValueError(
      "restricted candidate codebooks currently require zero auxiliaries"
    )
  if candidate_codebook is not None and fixed_codebook is not None:
    raise ValueError("choose either a fixed or candidate codebook")
  if (
      auxiliary_bits == 0
      and fixed_codebook is None
      and selector_formulation == "mobius-energy"
  ):
    if minimize_l1:
      raise ValueError(
        "L1 minimization is not supported by the Möbius-energy formulation"
      )
    if not integer_coefficients:
      raise ValueError(
        "the Möbius-energy formulation requires integer energies"
      )
    if candidate_codebook is not None:
      raise ValueError(
        "candidate codebooks are not supported by the Möbius-energy "
        "formulation"
      )
    return _synthesize_zero_auxiliary_modular_qubo_energy_gurobi(
      problem,
      coefficient_bound=coefficient_bound,
      timeout=timeout,
      verbose=verbose,
      seed=seed,
      threads=threads,
      nodefile_start_gb=nodefile_start_gb,
      soft_memory_limit_gb=soft_memory_limit_gb,
      initial_coefficients=initial_coefficients,
      initial_zero_witnesses=initial_zero_witnesses,
    )
  if auxiliary_bits == 0 and fixed_codebook is None:
    return _synthesize_zero_auxiliary_modular_qubo_gurobi(
      problem,
      coefficient_bound=coefficient_bound,
      timeout=timeout,
      minimize_l1=minimize_l1,
      verbose=verbose,
      seed=seed,
      threads=threads,
      nodefile_start_gb=nodefile_start_gb,
      soft_memory_limit_gb=soft_memory_limit_gb,
      selector_formulation=selector_formulation,
      initial_coefficients=initial_coefficients,
      initial_zero_witnesses=initial_zero_witnesses,
      integer_coefficients=integer_coefficients,
      lp_prefilter=lp_prefilter,
      relaxation_timeout=relaxation_timeout,
      candidate_codebook=candidate_codebook,
    )
  try:
    import gurobipy as gp
    from gurobipy import GRB
  except ImportError as error:
    raise RuntimeError("Gurobi is required for compact modular synthesis") from error

  feature_count = _coefficient_count(problem.n, auxiliary_bits)
  groups = problem.semantic_groups()
  normalized_codebook = None
  normalized_auxiliary_codebook = None
  if fixed_auxiliary_codebook is not None and fixed_codebook is None:
    raise ValueError(
      "a fixed auxiliary codebook requires a fixed original codebook"
    )
  if fixed_codebook is not None:
    normalized_codebook = {
      semantic: tuple(int(bit) for bit in original)
      for semantic, original in fixed_codebook.items()
    }
    if set(normalized_codebook) != set(groups):
      raise ValueError("fixed codebook must contain every valid semantic pair")
    for semantic, original in normalized_codebook.items():
      if original not in groups[semantic]:
        raise ValueError(f"invalid fixed representative for {semantic}")
    normalized_auxiliary_codebook = (
      {
        semantic: tuple(int(bit) for bit in auxiliary)
        for semantic, auxiliary in fixed_auxiliary_codebook.items()
      }
      if fixed_auxiliary_codebook is not None
      else {
        semantic: (0,) * auxiliary_bits for semantic in groups
      }
    )
    if set(normalized_auxiliary_codebook) != set(groups):
      raise ValueError(
        "fixed auxiliary codebook must contain every valid semantic pair"
      )
    if any(
        len(auxiliary) != auxiliary_bits
        or any(bit not in (0, 1) for bit in auxiliary)
        for auxiliary in normalized_auxiliary_codebook.values()
    ):
      raise ValueError("invalid fixed auxiliary word")
  model = gp.Model("fixed_modular_multiplication")
  model.Params.OutputFlag = int(verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  # Research searches must remain safe on a workstation.  Building and
  # solving one modulus at a time is intentional; do not let Gurobi consume
  # every hardware thread or spill an unbounded search tree into RAM.
  model.Params.Threads = threads
  model.Params.NodefileStart = nodefile_start_gb
  model.Params.SoftMemLimit = soft_memory_limit_gb
  if timeout is not None:
    model.Params.TimeLimit = max(0.0, timeout)
  coefficients = model.addVars(
    feature_count,
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=GRB.INTEGER if integer_coefficients else GRB.CONTINUOUS,
    name="coefficient",
  )
  if initial_coefficients is not None:
    if len(initial_coefficients) != feature_count:
      raise ValueError(
        f"expected {feature_count} initial coefficients"
      )
    for index, value in enumerate(initial_coefficients):
      coefficients[index].Start = float(value)
  initial_selected = (
    {
      (
        tuple(map(int, original)),
        tuple(map(int, auxiliary)),
      )
      for _semantic, original, auxiliary in initial_zero_witnesses
    }
    if initial_zero_witnesses is not None else set()
  )
  selectors: dict[tuple[int, int], list[gp.Var]] = {
    semantic: [] for semantic in groups
  }
  big_m = coefficient_bound * feature_count + 1
  for row_index, original in enumerate(
      itertools.product((0, 1), repeat=problem.n)
  ):
    semantic = problem.residues(original)
    valid = semantic in groups
    for auxiliary_index, auxiliary in enumerate(
        itertools.product((0, 1), repeat=auxiliary_bits)
    ):
      features = _features(original, auxiliary)
      energy = gp.quicksum(
        feature * coefficients[index]
        for index, feature in enumerate(features)
        if feature
      )
      model.addConstr(energy >= (0 if valid else 1))
      if valid and normalized_codebook is None:
        selector = model.addVar(
          vtype=GRB.BINARY,
          name=f"zero_{row_index}_{auxiliary_index}",
        )
        selector.Start = float((original, auxiliary) in initial_selected)
        if selector_formulation == "indicator":
          model.addGenConstrIndicator(
            selector,
            True,
            energy,
            GRB.EQUAL,
            0.0,
            name=f"selected_zero_{row_index}_{auxiliary_index}",
          )
        else:
          model.addConstr(energy <= big_m * (1 - selector))
        selectors[semantic].append(selector)
      elif (
          valid
          and original == normalized_codebook[semantic]
          and auxiliary == normalized_auxiliary_codebook[semantic]
      ):
        model.addConstr(energy == 0)
  if normalized_codebook is None:
    for semantic, semantic_selectors in selectors.items():
      if not semantic_selectors:
        raise AssertionError(f"basis has no representatives for {semantic}")
      # Choosing exactly one witness is projection-equivalent to choosing at
      # least one: every feasible QUBO has a zero in the fiber and we may mark
      # any one such row.  Equality removes the exponential selector symmetry
      # caused by independently marking arbitrary subsets of multiple zeros.
      model.addConstr(gp.quicksum(semantic_selectors) == 1)

  if minimize_l1:
    absolute = model.addVars(
      feature_count, lb=0, ub=coefficient_bound, name="absolute"
    )
    for index in range(feature_count):
      model.addConstr(absolute[index] >= coefficients[index])
      model.addConstr(absolute[index] >= -coefficients[index])
    model.setObjective(gp.quicksum(absolute.values()), GRB.MINIMIZE)
  else:
    model.setObjective(0.0)
  model.optimize()

  status_names = {
    GRB.OPTIMAL: "sat",
    GRB.TIME_LIMIT: "timeout",
    GRB.INFEASIBLE: "unsat",
    GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if model.SolCount == 0:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=(),
      status=status,
      message="no feasible QUBO found within the requested limits",
    )
  raw_result = tuple(
    float(coefficients[index].X) for index in range(feature_count)
  )
  result = (
    tuple(int(round(value)) for value in raw_result)
    if integer_coefficients
    else _primitive_integer_coefficients(raw_result)
  )
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, result, auxiliary_bits
    )
  )
  if not verified:
    raise AssertionError(f"Gurobi returned an invalid QUBO: {message}")
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=auxiliary_bits,
    coefficients=result,
    status="sat" if status == "sat" else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )


def _spin_qubo_to_boolean_coefficients(
    original_variables: int,
    auxiliary_bits: int,
    couplings: Sequence[float],
    *,
    denominator_limit: int = 1_000_000,
) -> tuple[int, ...]:
  """Convert ``1 + h*s + J*s*s`` to primitive integer QUBO order."""
  total = original_variables + auxiliary_bits
  expected = total + total * (total - 1) // 2
  if len(couplings) != expected:
    raise ValueError(f"expected {expected} normalized spin couplings")
  normalized = tuple(
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in couplings
  )
  fields = normalized[:total]
  pair_values = normalized[total:]
  pairs = {}
  incident = [Fraction(0)] * total
  offset = Fraction(1)
  index = 0
  for first in range(total):
    for second in range(first + 1, total):
      value = pair_values[index]
      index += 1
      pairs[(first, second)] = 4 * value
      incident[first] += value
      incident[second] += value
      offset += value
  linear = tuple(
    2 * fields[index] - 2 * incident[index]
    for index in range(total)
  )
  offset -= sum(fields)
  rational = _assemble_coefficients(
    original_variables, auxiliary_bits, linear, pairs, offset
  )
  denominator = math.lcm(*(value.denominator for value in rational))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in rational
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  if divisor > 1:
    integers = tuple(value // divisor for value in integers)
  return integers


def _boolean_qubo_to_normalized_spin_couplings(
    coefficients: Sequence[int | float],
    original_variables: int,
    auxiliary_bits: int = 0,
) -> tuple[float, ...]:
  """Convert a nonnegative Boolean QUBO to ``1 + h*s + J*s*s``."""
  total_bits = original_variables + auxiliary_bits
  expected = _coefficient_count(original_variables, auxiliary_bits)
  if len(coefficients) != expected:
    raise ValueError(f"expected {expected} Boolean QUBO coefficients")
  position = 0
  linear = [0.0] * total_bits
  pairs_by_index = {}
  for original in range(original_variables):
    linear[original] = float(coefficients[position])
    position += 1
  for first in range(original_variables):
    for second in range(first + 1, original_variables):
      pairs_by_index[first, second] = float(coefficients[position])
      position += 1
  for auxiliary in range(auxiliary_bits):
    for original in range(original_variables):
      pairs_by_index[
        original, original_variables + auxiliary
      ] = float(coefficients[position])
      position += 1
  for auxiliary in range(auxiliary_bits):
    linear[original_variables + auxiliary] = float(coefficients[position])
    position += 1
  for first in range(auxiliary_bits):
    for second in range(first + 1, auxiliary_bits):
      pairs_by_index[
        original_variables + first, original_variables + second
      ] = float(coefficients[position])
      position += 1
  if position != len(coefficients) - 1:
    raise AssertionError("incorrect Boolean QUBO coefficient partition")
  constant = float(coefficients[-1]) + sum(linear) / 2.0
  fields = [value / 2.0 for value in linear]
  pairs = []
  for first in range(total_bits):
    for second in range(first + 1, total_bits):
      value = pairs_by_index.get((first, second), 0.0) / 4.0
      pairs.append(value)
      fields[first] += value
      fields[second] += value
      constant += value
  if constant <= 0:
    raise ValueError(
      "a nonzero nonnegative QUBO must have positive hypercube average"
    )
  return tuple(value / constant for value in (*fields, *pairs))


def _primitive_integer_coefficients(
    coefficients: Sequence[int | float],
    *,
    denominator_limit: int = 1_000_000,
) -> tuple[int, ...]:
  """Rationally reconstruct and primitively scale QUBO coefficients."""
  rational = tuple(
    Fraction(float(value)).limit_denominator(denominator_limit)
    for value in coefficients
  )
  denominator = math.lcm(*(value.denominator for value in rational))
  integers = tuple(
    value.numerator * (denominator // value.denominator)
    for value in rational
  )
  divisor = math.gcd(*(abs(value) for value in integers))
  return (
    tuple(value // divisor for value in integers)
    if divisor > 1 else integers
  )


def synthesize_normalized_existential_modular_multiplication_qubo(
    problem: (
      ExistentialModularMultiplicationProblem | ExistentialModularSquareProblem
    ),
    auxiliary_bits: int,
    *,
    timeout: float | None = None,
    verbose: bool = False,
    seed: int = 0,
    threads: int = 4,
    nodefile_start_gb: float = 0.5,
    soft_memory_limit_gb: float = 2.0,
    square_max_output_exceptions: int | None = None,
    square_max_input_carry_cost: int | None = None,
    fixed_max_left_exceptions: int | None = None,
    auxiliary_color_by_left_valuation: bool = False,
    auxiliary_color_left_unit_depth: int = 0,
    auxiliary_color_affine: bool = False,
    fix_auxiliary_color_by_key: bool = False,
    fix_auxiliary_color_one_hot_valuation: bool = False,
    recovery_timeout: float = 60.0,
    selector_formulation: str = "indicator",
    initial_global_rows: int = 4096,
    fixed_codebook: Mapping[
      tuple[int, int], Sequence[int]
    ] | None = None,
    candidate_codebook: Mapping[
      tuple[int, int], Sequence[Sequence[int]]
    ] | None = None,
    initial_coefficients: Sequence[int | float] | None = None,
    initial_zero_witnesses: Sequence[
      tuple[tuple[int, int], Sequence[int], Sequence[int]]
    ] | None = None,
) -> ModularQuboEncoding:
  """Run coefficient-bound-free Gurobi discovery at a fixed aux width.

  Every globally nonnegative nonzero QUBO has a spin expansion whose constant
  is its positive hypercube average and whose Fourier coefficients have
  magnitude at most that constant.  Normalizing the constant to one therefore
  bounds every field and pair coupling by one without excluding any QUBO.
  This applies equally to fixed products and variable-output modular squares.
  Callers minimize variables by trying ``auxiliary_bits=0, 1, ...``.
  """
  if auxiliary_bits < 0:
    raise ValueError("auxiliary_bits must be nonnegative")
  if threads < 1:
    raise ValueError("threads must be positive")
  if recovery_timeout <= 0:
    raise ValueError("recovery timeout must be positive")
  if initial_global_rows < 0:
    raise ValueError("initial global row count cannot be negative")
  if fixed_codebook is not None and candidate_codebook is not None:
    raise ValueError("choose either a fixed or candidate codebook")
  if (
      square_max_output_exceptions is not None
      and square_max_output_exceptions < 0
  ):
    raise ValueError("square output exception budget cannot be negative")
  if (
      square_max_input_carry_cost is not None
      and square_max_input_carry_cost < 0
  ):
    raise ValueError("square input carry budget cannot be negative")
  if (
      fixed_max_left_exceptions is not None
      and fixed_max_left_exceptions < 0
  ):
    raise ValueError("fixed-product left exception budget cannot be negative")
  if not isinstance(problem, ExistentialModularSquareProblem) and (
      square_max_output_exceptions is not None
      or square_max_input_carry_cost is not None
  ):
    raise ValueError("square structure bounds require a square problem")
  if isinstance(problem, ExistentialModularSquareProblem) and (
      fixed_max_left_exceptions is not None
  ):
    raise ValueError("fixed-product structure bounds require a product")
  if auxiliary_color_by_left_valuation and (
      isinstance(problem, ExistentialModularSquareProblem)
      or auxiliary_bits == 0
  ):
    raise ValueError(
      "valuation-colored auxiliaries require a fixed product with auxiliaries"
    )
  if auxiliary_color_left_unit_depth < 0:
    raise ValueError("auxiliary unit depth cannot be negative")
  if auxiliary_color_left_unit_depth and not (
      auxiliary_color_by_left_valuation
  ):
    raise ValueError(
      "auxiliary unit depth requires valuation-colored auxiliaries"
    )
  if auxiliary_color_affine and not auxiliary_color_by_left_valuation:
    raise ValueError(
      "affine auxiliary colors require valuation-colored auxiliaries"
    )
  if fix_auxiliary_color_by_key and not (
      auxiliary_color_by_left_valuation
  ):
    raise ValueError(
      "fixed keyed auxiliary colors require valuation-colored auxiliaries"
    )
  if fix_auxiliary_color_one_hot_valuation and not (
      auxiliary_color_by_left_valuation
  ):
    raise ValueError(
      "one-hot valuation colors require valuation-colored auxiliaries"
    )
  if (
      fix_auxiliary_color_by_key
      and fix_auxiliary_color_one_hot_valuation
  ):
    raise ValueError("choose only one fixed auxiliary color scheme")
  try:
    import gurobipy as gp
    import numpy as np
    from scipy.sparse import coo_array
  except ImportError as error:
    raise RuntimeError(
      "Gurobi, NumPy, and SciPy are required for normalized synthesis"
    ) from error

  total = problem.n + auxiliary_bits
  row_count = 1 << total
  words = np.arange(row_count, dtype=np.uint64)
  shifts = np.arange(total - 1, -1, -1, dtype=np.uint64)
  bits = ((words[:, None] >> shifts[None, :]) & 1).astype(np.int8)
  spins = 2 * bits - 1
  coupling_count = total + total * (total - 1) // 2
  features = np.empty((row_count, coupling_count), dtype=np.int8)
  features[:, :total] = spins
  column = total
  for first in range(total):
    for second in range(first + 1, total):
      features[:, column] = spins[:, first] * spins[:, second]
      column += 1

  original_bits = bits[:, :problem.n]
  if isinstance(problem, ExistentialModularSquareProblem):
    split = len(problem.input_basis)
    left = (
      original_bits[:, :split]
      @ np.asarray(problem.input_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      original_bits[:, split:problem.n]
      @ np.asarray(problem.output_basis, dtype=np.int64)
    ) % problem.modulus
    valid = (left * left) % problem.modulus == right
    model_name = "normalized_modular_square"
  else:
    split = len(problem.left_basis)
    left = (
      original_bits[:, :split]
      @ np.asarray(problem.left_basis, dtype=np.int64)
    ) % problem.modulus
    right = (
      original_bits[:, split:problem.n]
      @ np.asarray(problem.right_basis, dtype=np.int64)
    ) % problem.modulus
    valid = (left * right) % problem.modulus == problem.target
    model_name = "normalized_fixed_modular_multiplication"
  invalid = (~valid).astype(float)
  all_valid_rows = np.flatnonzero(valid)
  if fixed_codebook is not None or candidate_codebook is not None:
    groups = problem.semantic_groups()
    normalized_candidates = (
      {
        semantic: (tuple(map(int, original)),)
        for semantic, original in fixed_codebook.items()
      }
      if fixed_codebook is not None else
      {
        semantic: tuple(dict.fromkeys(
          tuple(map(int, original)) for original in originals
        ))
        for semantic, originals in candidate_codebook.items()
      }
    )
    if set(normalized_candidates) != set(groups):
      raise ValueError(
        "codebook candidates must contain every valid semantic group"
      )
    for semantic, originals in normalized_candidates.items():
      if not originals:
        raise ValueError(f"empty candidate codebook group {semantic}")
      if any(original not in groups[semantic] for original in originals):
        raise ValueError(
          f"invalid candidate codebook representative for {semantic}"
        )
    candidate_sets = {
      semantic: set(originals)
      for semantic, originals in normalized_candidates.items()
    }
    valid_rows = np.asarray([
      int(row) for row in all_valid_rows
      if tuple(map(int, original_bits[row]))
      in candidate_sets[(int(left[row]), int(right[row]))]
    ], dtype=int)
  else:
    valid_rows = all_valid_rows
  semantics = tuple(zip(left[valid_rows].tolist(), right[valid_rows].tolist()))
  group_names = tuple(sorted(set(semantics)))
  group_for_semantic = {
    semantic: index for index, semantic in enumerate(group_names)
  }

  model = gp.Model(model_name)
  model.Params.OutputFlag = int(verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.NodefileStart = nodefile_start_gb
  model.Params.SoftMemLimit = soft_memory_limit_gb
  # Discovery needs any strictly positive normalized margin; optimizing that
  # margin further only burns branch-and-bound time.  Once this threshold is
  # reached the selected lifted codebook is exactified by an unbounded LP.
  model.Params.BestObjStop = 1e-4
  deadline = None if timeout is None else time.monotonic() + timeout
  continuous = model.addMVar(
    coupling_count + 1,
    lb=np.concatenate((np.full(coupling_count, -1.0), (0.0,))),
    ub=np.concatenate((np.full(coupling_count, 1.0), (2.0,))),
    name="continuous",
  )
  coupling = continuous[:coupling_count]
  margin = continuous[coupling_count]
  if initial_coefficients is not None:
    coupling.Start = np.asarray(
      _boolean_qubo_to_normalized_spin_couplings(
        initial_coefficients, problem.n, auxiliary_bits
      ),
      dtype=float,
    )
  selector = model.addMVar(
    len(valid_rows), vtype=gp.GRB.BINARY, name="zero"
  )
  if selector_formulation == "indicator":
    coupling_variables = [
      coupling[index].item() for index in range(coupling_count)
    ]
    for position, row in enumerate(valid_rows):
      model.addGenConstrIndicator(
        selector[position],
        True,
        gp.LinExpr(
          features[row].tolist(), coupling_variables
        ),
        gp.GRB.EQUAL,
        -1.0,
        name=f"selected_zero_{position}",
      )
  elif selector_formulation == "big-m":
    big_m = coupling_count + 1.0
    model.addConstr(
      features[valid_rows] @ coupling + big_m * selector
      <= np.full(len(valid_rows), big_m - 1.0),
      name="selected_zero",
    )
  else:
    raise ValueError(
      "selector_formulation must be indicator or big-m"
    )
  group_rows = np.asarray(
    [group_for_semantic[semantic] for semantic in semantics], dtype=int
  )
  group_columns = np.arange(len(valid_rows), dtype=int)
  group_matrix = coo_array(
    (
      np.ones(len(valid_rows)),
      (group_rows, group_columns),
    ),
    shape=(len(group_names), len(valid_rows)),
  ).tocsr()
  model.addMConstr(
    group_matrix,
    selector,
    gp.GRB.EQUAL,
    np.ones(len(group_names)),
    name="one_zero_per_semantic",
  )

  positions_by_group = {
    group: np.flatnonzero(group_rows == group).tolist()
    for group in range(len(group_names))
  }
  if initial_zero_witnesses is not None:
    initial_selected = {
      (
        tuple(map(int, original)),
        tuple(map(int, auxiliary)),
      )
      for _semantic, original, auxiliary in initial_zero_witnesses
    }
    start = np.zeros(len(valid_rows))
    for group, positions in positions_by_group.items():
      matching = [
        position for position in positions
        if (
          tuple(map(int, original_bits[valid_rows[position]])),
          tuple(map(int, bits[valid_rows[position], problem.n:])),
        ) in initial_selected
      ]
      if len(matching) != 1:
        raise ValueError(
          f"initial witnesses select {len(matching)} rows in group "
          f"{group}, expected exactly one"
        )
      start[matching[0]] = 1.0
    selector.Start = start
  if auxiliary_bits:
    def auxiliary_word(position):
      return tuple(map(
        int, bits[valid_rows[position], problem.n:]
      ))

    # Auxiliary bit complements and permutations preserve the class of
    # quadratic functions.  Pinning the first semantic color to zero and
    # sorting the second color therefore removes only equivalent solutions.
    first_zero = [
      position for position in positions_by_group[0]
      if not any(auxiliary_word(position))
    ]
    model.addConstr(
      gp.quicksum(selector[position] for position in first_zero) == 1,
      name="auxiliary_complement_symmetry",
    )
    if auxiliary_bits > 1 and len(group_names) > 1:
      canonical_second = [
        position for position in positions_by_group[1]
        if tuple(sorted(auxiliary_word(position))) == auxiliary_word(position)
      ]
      model.addConstr(
        gp.quicksum(
          selector[position] for position in canonical_second
        ) == 1,
        name="auxiliary_permutation_symmetry",
      )

    # Prime-power relations split naturally by the valuation of the left
    # residue.  Use that split only as a MIP start; it is never a constraint.
    prime = next(
      (divisor for divisor in range(2, math.isqrt(problem.modulus) + 1)
       if problem.modulus % divisor == 0),
      problem.modulus,
    )
    reduced_modulus = problem.modulus
    while reduced_modulus % prime == 0:
      reduced_modulus //= prime
    prime_power = reduced_modulus == 1

    def valuation(residue):
      if not prime_power:
        return residue
      if residue == 0:
        return problem.modulus.bit_length()
      result = 0
      while residue % prime == 0:
        residue //= prime
        result += 1
      return result

    start = np.zeros(len(valid_rows))
    for group, (left_residue, _right_residue) in enumerate(group_names):
      left_valuation = valuation(left_residue)
      label = left_valuation
      if auxiliary_color_left_unit_depth:
        unit = left_residue
        for _ in range(left_valuation):
          if unit % prime:
            break
          unit //= prime
        unit_residue = unit % (
          prime ** auxiliary_color_left_unit_depth
        )
        unit_index = max(0, (unit_residue - 1) // prime)
        units_per_valuation = (
          (prime - 1)
          * prime ** (auxiliary_color_left_unit_depth - 1)
        )
        label = left_valuation * units_per_valuation + unit_index
      label %= 1 << auxiliary_bits
      desired = tuple(
        (label >> (auxiliary_bits - 1 - bit)) & 1
        for bit in range(auxiliary_bits)
      )
      candidates = [
        position for position in positions_by_group[group]
        if auxiliary_word(position) == desired
      ]
      if group == 0:
        candidates = first_zero
      elif group == 1 and auxiliary_bits > 1:
        canonical = [
          position for position in candidates
          if tuple(sorted(auxiliary_word(position)))
          == auxiliary_word(position)
        ]
        candidates = canonical or canonical_second
      chosen = min(
        candidates,
        key=lambda position: (
          int(original_bits[valid_rows[position]].sum()),
          position,
        ),
      )
      start[chosen] = 1.0
    selector.Start = start

    if auxiliary_color_by_left_valuation:
      labels = range(1 << auxiliary_bits)
      def color_key(left_residue):
        left_valuation = valuation(left_residue)
        if not auxiliary_color_left_unit_depth:
          return (left_valuation,)
        unit = left_residue
        for _ in range(left_valuation):
          if unit % prime:
            break
          unit //= prime
        return (
          left_valuation,
          unit % (prime ** auxiliary_color_left_unit_depth),
        )

      keys = {
        group: color_key(left_residue)
        for group, (left_residue, _right_residue)
        in enumerate(group_names)
      }
      key_names = tuple(sorted(set(keys.values())))
      key_index = {key: index for index, key in enumerate(key_names)}
      colors = model.addVars(
        range(len(key_names)),
        labels,
        vtype=gp.GRB.BINARY,
        name="valuation_color",
      )
      if (
          fix_auxiliary_color_by_key
          and len(key_names) > (1 << auxiliary_bits)
      ):
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=(),
          status="unsat",
          message=(
            f"{len(key_names)} valuation/unit keys do not fit in "
            f"{auxiliary_bits} auxiliary bits"
          ),
        )
      if (
          fix_auxiliary_color_one_hot_valuation
          and max(key[0] for key in key_names) >= auxiliary_bits
      ):
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=(),
          status="unsat",
          message=(
            "the valuation classes do not fit in the requested one-hot "
            "auxiliary width"
          ),
        )
      for color_class, key in enumerate(key_names):
        model.addConstr(
          gp.quicksum(
            colors[color_class, label] for label in labels
          ) == 1,
          name=f"one_valuation_color_{color_class}",
        )
        preferred = (
          color_class if fix_auxiliary_color_by_key else
          1 << key[0] if fix_auxiliary_color_one_hot_valuation else
          color_class % (1 << auxiliary_bits)
          if auxiliary_color_left_unit_depth else
          key[0] % (1 << auxiliary_bits)
        )
        for label in labels:
          colors[color_class, label].Start = float(label == preferred)
          if (
              fix_auxiliary_color_by_key
              or fix_auxiliary_color_one_hot_valuation
          ):
            model.addConstr(
              colors[color_class, label] == int(label == preferred),
              name=f"fix_valuation_color_{color_class}_{label}",
            )
      for group, key in keys.items():
        color_class = key_index[key]
        for label in labels:
          word = tuple(
            (label >> (auxiliary_bits - 1 - bit)) & 1
            for bit in range(auxiliary_bits)
          )
          model.addConstr(
            gp.quicksum(
              selector[position]
              for position in positions_by_group[group]
              if auxiliary_word(position) == word
            ) == colors[color_class, label],
            name=f"share_valuation_color_{group}_{label}",
          )
      if auxiliary_color_affine:
        valuation_width = max(
          1, max(key[0] for key in key_names).bit_length()
        )
        unit_width = (
          max(1, (prime ** auxiliary_color_left_unit_depth - 1).bit_length())
          if auxiliary_color_left_unit_depth else 0
        )

        def affine_inputs(key):
          return (
            (1,)
            + tuple(
              key[0] >> bit & 1 for bit in range(valuation_width)
            )
            + (tuple(
              key[1] >> bit & 1 for bit in range(unit_width)
            ) if unit_width else ())
          )

        affine_width = 1 + valuation_width + unit_width
        affine = model.addVars(
          auxiliary_bits,
          affine_width,
          vtype=gp.GRB.BINARY,
          name="auxiliary_color_affine",
        )
        for output_bit in range(auxiliary_bits):
          valuation_bit = auxiliary_bits - 1 - output_bit
          for input_bit in range(affine_width):
            affine[output_bit, input_bit].Start = float(
              input_bit == 1 + valuation_bit
              and valuation_bit < valuation_width
            )
        for color_class, key in enumerate(key_names):
          inputs = affine_inputs(key)
          for output_bit in range(auxiliary_bits):
            selected_bit = gp.quicksum(
              (
                (label >> (auxiliary_bits - 1 - output_bit)) & 1
              ) * colors[color_class, label]
              for label in labels
            )
            active = [
              affine[output_bit, input_bit]
              for input_bit, value in enumerate(inputs) if value
            ]
            carry = model.addVar(
              lb=0,
              ub=len(active) // 2,
              vtype=gp.GRB.INTEGER,
              name=f"auxiliary_color_carry_{color_class}_{output_bit}",
            )
            model.addConstr(
              gp.quicksum(active) - selected_bit == 2 * carry,
              name=f"affine_auxiliary_color_{color_class}_{output_bit}",
            )
  if isinstance(problem, ExistentialModularSquareProblem):
    input_word_by_position = {
      position: tuple(map(int, original_bits[row, :split]))
      for position, row in enumerate(valid_rows)
    }
    output_word_by_position = {
      position: tuple(map(int, original_bits[row, split:problem.n]))
      for position, row in enumerate(valid_rows)
    }

    if square_max_output_exceptions is not None:
      groups_by_output: dict[int, list[int]] = {}
      for group, (_operand, output_residue) in enumerate(group_names):
        groups_by_output.setdefault(output_residue, []).append(group)
      exceptions = []
      for output_residue, output_groups in sorted(groups_by_output.items()):
        words = sorted({
          output_word_by_position[position]
          for group in output_groups
          for position in positions_by_group[group]
        })
        word_variables = {
          word: model.addVar(
            vtype=gp.GRB.BINARY,
            name=f"output_word_{output_residue}_{number}",
          )
          for number, word in enumerate(words)
        }
        model.addConstr(
          gp.quicksum(word_variables.values()) == 1,
          name=f"one_output_word_{output_residue}",
        )
        preferred_word = min(words, key=lambda word: (sum(word), word))
        for word, variable in word_variables.items():
          variable.Start = float(word == preferred_word)
        for group in output_groups:
          exception = model.addVar(
            vtype=gp.GRB.BINARY, name=f"output_exception_{group}"
          )
          exception.Start = 0.0
          exceptions.append(exception)
          for position in positions_by_group[group]:
            model.addConstr(
              selector[position]
              <= (
                word_variables[output_word_by_position[position]]
                + exception
              ),
              name=f"shared_output_{group}_{position}",
            )
      model.addConstr(
        gp.quicksum(exceptions) <= square_max_output_exceptions,
        name="output_exception_budget",
      )

    if square_max_input_carry_cost is not None:
      graph = RadixCarryGraph.build(
        problem.modulus, problem.input_basis
      )
      minimum_cost, preferred_path = graph.shortest_walk()
      if square_max_input_carry_cost < minimum_cost:
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=(),
          status="unsat",
          message=(
            f"input carry budget {square_max_input_carry_cost} is below "
            f"the radix-graph minimum {minimum_cost}"
          ),
        )
      group_for_input = {
        operand: group
        for group, (operand, _output) in enumerate(group_names)
      }
      input_word_variables = {}
      for residue in range(problem.modulus):
        group = group_for_input[residue]
        positions_for_word: dict[tuple[int, ...], list[int]] = {}
        for position in positions_by_group[group]:
          positions_for_word.setdefault(
            input_word_by_position[position], []
          ).append(position)
        for number, (word, positions) in enumerate(
            sorted(positions_for_word.items())
        ):
          variable = model.addVar(
            vtype=gp.GRB.BINARY,
            name=f"input_word_{residue}_{number}",
          )
          variable.Start = float(word == preferred_path[residue])
          input_word_variables[residue, word] = variable
          model.addConstr(
            variable == gp.quicksum(
              selector[position] for position in positions
            ),
            name=f"select_input_word_{residue}_{number}",
          )

      carry_terms = []
      for residue in range(problem.modulus - 1):
        for first_number, first in enumerate(graph.layers[residue]):
          for second_number, second in enumerate(graph.layers[residue + 1]):
            transition = model.addVar(
              vtype=gp.GRB.BINARY,
              name=(
                f"carry_{residue}_{first_number}_{second_number}"
              ),
            )
            first_variable = input_word_variables[residue, first]
            second_variable = input_word_variables[residue + 1, second]
            transition.Start = float(
              first == preferred_path[residue]
              and second == preferred_path[residue + 1]
            )
            model.addConstr(transition <= first_variable)
            model.addConstr(transition <= second_variable)
            model.addConstr(
              transition >= first_variable + second_variable - 1
            )
            carry_terms.append(
              graph.edge_cost(first, second) * transition
            )
      model.addConstr(
        gp.quicksum(carry_terms) <= square_max_input_carry_cost,
        name="input_carry_budget",
      )
  elif fixed_max_left_exceptions is not None:
    groups_by_left: dict[int, list[int]] = {}
    for group, (left_residue, _right_residue) in enumerate(group_names):
      groups_by_left.setdefault(left_residue, []).append(group)
    exceptions = []
    for left_residue, left_groups in sorted(groups_by_left.items()):
      words = sorted({
        tuple(map(int, original_bits[row, :split]))
        for group in left_groups
        for position in positions_by_group[group]
        for row in (valid_rows[position],)
      })
      word_variables = {
        word: model.addVar(
          vtype=gp.GRB.BINARY,
          name=f"fixed_left_word_{left_residue}_{number}",
        )
        for number, word in enumerate(words)
      }
      model.addConstr(
        gp.quicksum(word_variables.values()) == 1,
        name=f"one_fixed_left_word_{left_residue}",
      )
      preferred_word = min(words, key=lambda word: (sum(word), word))
      for word, variable in word_variables.items():
        variable.Start = float(word == preferred_word)
      for group in left_groups:
        exception = model.addVar(
          vtype=gp.GRB.BINARY, name=f"fixed_left_exception_{group}"
        )
        exception.Start = 0.0
        exceptions.append(exception)
        for position in positions_by_group[group]:
          row = valid_rows[position]
          word = tuple(map(int, original_bits[row, :split]))
          model.addConstr(
            selector[position] <= word_variables[word] + exception,
            name=f"share_fixed_left_{group}_{position}",
          )
    model.addConstr(
      gp.quicksum(exceptions) <= fixed_max_left_exceptions,
      name="fixed_left_exception_budget",
    )
  model.setObjective(margin, gp.GRB.MAXIMIZE)

  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.USER_OBJ_LIMIT: "objective_target",
    gp.GRB.INFEASIBLE: "unsat",
    gp.GRB.INF_OR_UNBD: "infeasible_or_unbounded",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }

  # Constraint generation keeps the Gurobi model far smaller than the full
  # 2**(n+aux) row matrix.  Separation is exhaustive after every solve, so
  # termination without a violation is the same exact model, not a heuristic.
  active = set(map(int, all_valid_rows))
  invalid_rows = np.flatnonzero(~valid)
  if initial_global_rows == 0:
    active.update(map(int, invalid_rows))
  else:
    stride = max(1, len(invalid_rows) // initial_global_rows)
    active.update(map(int, invalid_rows[::stride]))

  def add_global_rows(rows):
    selected_rows = np.asarray(tuple(rows), dtype=int)
    model.addMConstr(
      np.column_stack((
        features[selected_rows],
        -invalid[selected_rows],
      )),
      continuous,
      gp.GRB.GREATER_EQUAL,
      -np.ones(len(selected_rows)),
      name="global",
    )

  add_global_rows(sorted(active))
  status = "timeout"
  while True:
    if deadline is not None:
      remaining = deadline - time.monotonic()
      if remaining <= 0:
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=(),
          status="timeout",
          message="normalized constraint generation timed out",
        )
      model.Params.TimeLimit = remaining
    model.optimize()
    status = status_names.get(model.Status, f"gurobi_{model.Status}")
    if model.SolCount == 0 or margin.X <= 1e-9:
      return ModularQuboEncoding(
        n=problem.n,
        nsubs=auxiliary_bits,
        coefficients=(),
        status=(
          status
          if model.SolCount == 0 or model.Status != gp.GRB.OPTIMAL
          else "unsat"
        ),
        message="no positive-margin normalized QUBO was found",
      )
    energies = 1.0 + features @ coupling.X
    gaps = np.where(valid, -energies, margin.X - energies)
    violating = np.flatnonzero(gaps > 1e-7)
    new_rows = [int(row) for row in violating if int(row) not in active]
    if not new_rows:
      break
    # Add the most violated rows first.  Batching amortizes reoptimization
    # while retaining a strict cap on model growth per round.
    new_rows.sort(key=lambda row: gaps[row], reverse=True)
    batch = new_rows[:8192]
    active.update(batch)
    add_global_rows(batch)

  coefficients = _spin_qubo_to_boolean_coefficients(
    problem.n, auxiliary_bits, coupling.X
  )
  verified, message, witnesses = (
    verify_existential_modular_multiplication_qubo(
      problem, coefficients, auxiliary_bits
    )
  )
  if not verified:
    # A MIP incumbent can be logically feasible while its floating spin
    # couplings are too noisy for direct rational reconstruction.  Preserve
    # the discrete result: extract the chosen zero representative in every
    # semantic group, solve that fixed codebook as a continuous LP, then
    # require exact exhaustive verification of the integer reconstruction.
    selected_codebook = {}
    selected_auxiliary_codebook = {}
    for group, semantic in enumerate(group_names):
      position = max(
        positions_by_group[group],
        key=lambda candidate: selector[candidate].X,
      )
      row = valid_rows[position]
      selected_codebook[semantic] = tuple(
        map(int, original_bits[row])
      )
      selected_auxiliary_codebook[semantic] = tuple(
        map(int, bits[row, problem.n:])
      )
    candidate_zero_witnesses = tuple(
      (
        semantic,
        selected_codebook[semantic],
        selected_auxiliary_codebook[semantic],
      )
      for semantic in group_names
    )
    recovered = synthesize_existential_modular_multiplication_qubo_scipy(
      problem,
      auxiliary_bits,
      coefficient_bound=None,
      timeout=recovery_timeout,
      fixed_codebook=selected_codebook,
      fixed_auxiliary_codebook=selected_auxiliary_codebook,
    )
    if recovered.coefficients:
      recovered_integers = _primitive_integer_coefficients(
        recovered.coefficients
      )
      recovered_verified, recovered_message, recovered_witnesses = (
        verify_existential_modular_multiplication_qubo(
          problem, recovered_integers, auxiliary_bits
        )
      )
      if recovered_verified:
        return ModularQuboEncoding(
          n=problem.n,
          nsubs=auxiliary_bits,
          coefficients=recovered_integers,
          status=(
            "sat" if status == "sat" else f"feasible_{status}"
          ),
          message=recovered_message,
          zero_witnesses=recovered_witnesses,
        )
    integer_recovered = synthesize_existential_modular_multiplication_qubo(
      problem,
      auxiliary_bits,
      coefficient_bound=65536,
      timeout=recovery_timeout,
      verbose=verbose,
      fixed_codebook=selected_codebook,
      fixed_auxiliary_codebook=selected_auxiliary_codebook,
      threads=threads,
      nodefile_start_gb=nodefile_start_gb,
      soft_memory_limit_gb=soft_memory_limit_gb,
    )
    if integer_recovered.coefficients:
      return ModularQuboEncoding(
        n=problem.n,
        nsubs=auxiliary_bits,
        coefficients=integer_recovered.coefficients,
        status=(
          "sat" if status == "sat" else f"feasible_{status}"
        ),
        message=integer_recovered.message,
        zero_witnesses=integer_recovered.zero_witnesses,
      )
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=(),
      status="numerical_failure",
      message=message,
      candidate_zero_witnesses=candidate_zero_witnesses,
    )
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=auxiliary_bits,
    coefficients=coefficients,
    status="sat" if status == "sat" else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )


def synthesize_grouped_integer_existential_qubo(
    problem: (
      AffineModularMultiplicationProblem
      | ExistentialModularMultiplicationProblem
      | ExistentialModularSquareProblem
    ),
    *,
    coefficient_bound: int = 1024,
    timeout: float | None = None,
    verbose: bool = False,
    seed: int = 0,
    threads: int = 4,
    nodefile_start_gb: float = 0.5,
    soft_memory_limit_gb: float = 2.0,
    fixed_codebook: Mapping[
      tuple[int, int], Sequence[int]
    ] | None = None,
) -> ModularQuboEncoding:
  """Discover a zero-auxiliary QUBO without representative selectors.

  Coefficients and therefore all Boolean-row energies are integral.  With no
  fixed codebook, after imposing nonnegative energy on valid rows, a semantic
  group with ``r`` raw representatives contains a zero whenever the sum of
  its energies is at most ``r - 1``.  This replaces potentially thousands of
  binary witness selectors with one inequality per semantic value.  A fixed
  codebook instead pins its selected rows to zero exactly; this is the cheap
  coefficient-polishing path for a known representative construction.

  The coefficient bound makes this a discovery backend, not a bound-free
  impossibility proof.  Every returned certificate is nevertheless checked
  exhaustively over the complete Boolean cube.
  """
  if coefficient_bound < 1:
    raise ValueError("coefficient_bound must be positive")
  if threads < 1:
    raise ValueError("threads must be positive")
  try:
    import gurobipy as gp
    import numpy as np
  except ImportError as error:
    raise RuntimeError("Gurobi and NumPy are required") from error

  originals = tuple(itertools.product((0, 1), repeat=problem.n))
  features = np.asarray([
    _features(original, ()) for original in originals
  ], dtype=np.int8)
  valid = np.asarray(
    [problem.is_valid(original) for original in originals], dtype=bool
  )
  lower = (~valid).astype(float)
  row_for_original = {
    original: row for row, original in enumerate(originals)
  }
  groups = problem.semantic_groups()
  normalized_codebook = None
  if fixed_codebook is not None:
    normalized_codebook = {
      semantic: tuple(map(int, original))
      for semantic, original in fixed_codebook.items()
    }
    if set(normalized_codebook) != set(groups):
      raise ValueError("fixed codebook must contain every valid semantic pair")
    for semantic, original in normalized_codebook.items():
      if original not in groups[semantic]:
        raise ValueError(f"invalid fixed representative for {semantic}")

  model = gp.Model("grouped_integer_existential_qubo")
  model.Params.OutputFlag = int(verbose)
  model.Params.IntegralityFocus = 1
  model.Params.MIPFocus = 1
  model.Params.Symmetry = 2
  model.Params.Seed = seed
  model.Params.Threads = threads
  model.Params.NodefileStart = nodefile_start_gb
  model.Params.SoftMemLimit = soft_memory_limit_gb
  if timeout is not None:
    model.Params.TimeLimit = timeout
  coefficients = model.addMVar(
    features.shape[1],
    lb=-coefficient_bound,
    ub=coefficient_bound,
    vtype=gp.GRB.INTEGER,
    name="coefficient",
  )
  model.addMConstr(
    features, coefficients, gp.GRB.GREATER_EQUAL, lower, name="global"
  )
  if normalized_codebook is not None:
    zero_rows = np.asarray([
      row_for_original[normalized_codebook[semantic]]
      for semantic in sorted(groups)
    ], dtype=int)
    model.addMConstr(
      features[zero_rows], coefficients, gp.GRB.EQUAL,
      np.zeros(len(zero_rows)), name="fixed_semantic_zero",
    )
  else:
    for index, semantic in enumerate(sorted(groups)):
      rows = np.asarray([
        row_for_original[original] for original in groups[semantic]
      ], dtype=int)
      group_feature_sum = np.asarray(
        features[rows].sum(axis=0)
      ).reshape(-1)
      model.addConstr(
        group_feature_sum @ coefficients <= len(rows) - 1,
        name=f"semantic_zero_{index}",
      )
  model.setObjective(0.0, gp.GRB.MINIMIZE)
  model.optimize()
  status_names = {
    gp.GRB.OPTIMAL: "sat",
    gp.GRB.TIME_LIMIT: "timeout",
    gp.GRB.INFEASIBLE: "unsat_within_bound",
    gp.GRB.MEM_LIMIT: "memory_limit",
    gp.GRB.INTERRUPTED: "interrupted",
  }
  status = status_names.get(model.Status, f"gurobi_{model.Status}")
  if model.SolCount == 0:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=0,
      coefficients=(),
      status=status,
      message="no bounded-integer grouped QUBO was found",
    )
  result = tuple(
    int(round(value)) for value in coefficients.X.tolist()
  )
  verifier = (
    verify_affine_modular_multiplication_qubo
    if isinstance(problem, AffineModularMultiplicationProblem)
    else verify_existential_modular_multiplication_qubo
  )
  verified, message, witnesses = verifier(problem, result, 0)
  if not verified:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=0,
      coefficients=result,
      status="numerical_failure",
      message=message,
    )
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=0,
    coefficients=result,
    status="sat" if model.Status == gp.GRB.OPTIMAL else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )


def synthesize_existential_modular_multiplication_qubo_scipy(
    problem: ExistentialModularMultiplicationProblem,
    auxiliary_bits: int = 0,
    *,
    coefficient_bound: float | None = 256.0,
    timeout: float | None = None,
    fixed_codebook: Mapping[tuple[int, int], Sequence[int]] | None = None,
    fixed_auxiliary_codebook: (
      Mapping[tuple[int, int], Sequence[int]] | None
    ) = None,
) -> ModularQuboEncoding:
  """Synthesize an existential modular QUBO with HiGHS via SciPy.

  QUBO coefficients are continuous.  Only the choices of zero-energy
  representatives are integral.  This is sufficient for existence: the
  constraint matrix is rational, so every feasible instance has a rational
  solution, which can subsequently be scaled to integer coefficients.

  The formulation is substantially easier than making the coefficients
  integral during codebook selection.  A fixed codebook removes all integer
  variables and reduces the problem to an ordinary linear program.
  """
  if auxiliary_bits < 0:
    raise ValueError("auxiliary_bits must be nonnegative")
  if coefficient_bound is not None and coefficient_bound <= 0:
    raise ValueError("coefficient_bound must be positive")
  if coefficient_bound is None and fixed_codebook is None:
    raise ValueError(
      "unbounded coefficients require a fixed codebook (no big-M selectors)"
    )
  if fixed_auxiliary_codebook is not None and fixed_codebook is None:
    raise ValueError(
      "a fixed auxiliary codebook requires a fixed original codebook"
    )
  try:
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import coo_array
  except ImportError as error:
    raise RuntimeError("SciPy is required for the HiGHS backend") from error

  groups = problem.semantic_groups()
  normalized_codebook = None
  normalized_auxiliary_codebook = None
  if fixed_codebook is not None:
    normalized_codebook = {
      semantic: tuple(int(bit) for bit in original)
      for semantic, original in fixed_codebook.items()
    }
    if set(normalized_codebook) != set(groups):
      raise ValueError("fixed codebook must contain every valid semantic pair")
    for semantic, original in normalized_codebook.items():
      if original not in groups[semantic]:
        raise ValueError(f"invalid fixed representative for {semantic}")
    normalized_auxiliary_codebook = (
      {
        semantic: tuple(int(bit) for bit in auxiliary)
        for semantic, auxiliary in fixed_auxiliary_codebook.items()
      }
      if fixed_auxiliary_codebook is not None
      else {
        semantic: (0,) * auxiliary_bits for semantic in groups
      }
    )
    if set(normalized_auxiliary_codebook) != set(groups):
      raise ValueError(
        "fixed auxiliary codebook must contain every valid semantic pair"
      )
    if any(
        len(auxiliary) != auxiliary_bits
        or any(bit not in (0, 1) for bit in auxiliary)
        for auxiliary in normalized_auxiliary_codebook.values()
    ):
      raise ValueError("invalid fixed auxiliary word")

  originals = tuple(itertools.product((0, 1), repeat=problem.n))
  auxiliaries = tuple(itertools.product((0, 1), repeat=auxiliary_bits))
  lifted = tuple(
    (original, auxiliary)
    for original in originals for auxiliary in auxiliaries
  )
  features = tuple(
    _features(original, auxiliary) for original, auxiliary in lifted
  )
  feature_count = _coefficient_count(problem.n, auxiliary_bits)
  valid_rows = tuple(
    index for index, (original, _auxiliary) in enumerate(lifted)
    if problem.is_valid(original)
  )
  selectors = (
    {row: feature_count + offset for offset, row in enumerate(valid_rows)}
    if normalized_codebook is None else {}
  )
  variable_count = feature_count + len(selectors)
  big_m = (
    coefficient_bound * feature_count
    if coefficient_bound is not None else None
  )

  entries_row: list[int] = []
  entries_column: list[int] = []
  entries_value: list[float] = []
  lower: list[float] = []
  upper: list[float] = []

  def add_constraint(
      terms: Iterable[tuple[int, float]],
      lower_bound: float,
      upper_bound: float,
  ) -> None:
    constraint = len(lower)
    for column, value in terms:
      if value:
        entries_row.append(constraint)
        entries_column.append(column)
        entries_value.append(value)
    lower.append(lower_bound)
    upper.append(upper_bound)

  for row, (original, _auxiliary) in enumerate(lifted):
    valid = problem.is_valid(original)
    energy = tuple(
      (column, float(value))
      for column, value in enumerate(features[row]) if value
    )
    add_constraint(energy, 0.0 if valid else 1.0, np.inf)
    if row in selectors:
      assert big_m is not None
      add_constraint(
        (*energy, (selectors[row], big_m)), -np.inf, big_m
      )

  if normalized_codebook is None:
    rows_by_semantic: dict[tuple[int, int], list[int]] = {
      semantic: [] for semantic in groups
    }
    for row in valid_rows:
      rows_by_semantic[problem.residues(lifted[row][0])].append(row)
    for semantic in sorted(groups):
      add_constraint(
        ((selectors[row], 1.0) for row in rows_by_semantic[semantic]),
        1.0,
        np.inf,
      )
  else:
    row_for_lifted = {
      (original, auxiliary): row
      for row, (original, auxiliary) in enumerate(lifted)
    }
    for semantic in sorted(groups):
      row = row_for_lifted[
        (
          normalized_codebook[semantic],
          normalized_auxiliary_codebook[semantic],
        )
      ]
      add_constraint(
        ((column, float(value)) for column, value in enumerate(features[row])
         if value),
        0.0,
        0.0,
      )

  matrix = coo_array(
    (entries_value, (entries_row, entries_column)),
    shape=(len(lower), variable_count),
  ).tocsc()
  coefficient_lower = (
    np.full(feature_count, -coefficient_bound)
    if coefficient_bound is not None else np.full(feature_count, -np.inf)
  )
  coefficient_upper = (
    np.full(feature_count, coefficient_bound)
    if coefficient_bound is not None else np.full(feature_count, np.inf)
  )
  variable_lower = np.concatenate((
    coefficient_lower,
    np.zeros(len(selectors)),
  ))
  variable_upper = np.concatenate((
    coefficient_upper,
    np.ones(len(selectors)),
  ))
  integrality = np.concatenate((
    np.zeros(feature_count, dtype=np.uint8),
    np.ones(len(selectors), dtype=np.uint8),
  ))
  options = {"presolve": True}
  if timeout is not None:
    options["time_limit"] = max(0.0, timeout)
  result = milp(
    np.zeros(variable_count),
    integrality=integrality,
    bounds=Bounds(variable_lower, variable_upper),
    constraints=LinearConstraint(matrix, np.asarray(lower), np.asarray(upper)),
    options=options,
  )
  status_names = {
    0: "sat",
    1: "timeout",
    2: "unsat",
    3: "unbounded",
    4: "solver_error",
  }
  status = status_names.get(result.status, f"scipy_{result.status}")
  if result.x is None:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=(),
      status=status,
      message=result.message,
    )
  coefficients = tuple(float(value) for value in result.x[:feature_count])
  verified, message, witnesses = verify_existential_modular_multiplication_qubo(
    problem, coefficients, auxiliary_bits, tolerance=1e-6
  )
  if not verified:
    return ModularQuboEncoding(
      n=problem.n,
      nsubs=auxiliary_bits,
      coefficients=coefficients,
      status="numerical_failure",
      message=message,
    )
  return ModularQuboEncoding(
    n=problem.n,
    nsubs=auxiliary_bits,
    coefficients=coefficients,
    status="sat" if status == "sat" else f"feasible_{status}",
    message=message,
    zero_witnesses=witnesses,
  )
