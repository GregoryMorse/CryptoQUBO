"""Exact sparse NTT multiplication QUBOs with O(n log n) variables.

This module completes the transform construction that was previously only an
asymptotic estimate in :mod:`docs.fast_multiplication_qubo_recurrence`.
Operands are split into base-``2**b`` limbs, zero padded, and transformed over
an NTT-friendly prime.  A bounded-degree Wallace network performs every
pointwise residue product.  A third transform binds the uncarried convolution,
and local carry equations bind that convolution to the ordinary binary output.

Every atom is a nonnegative equality square, an exact AND penalty, or an exact
half/full-adder square.  Consequently the sum is an ideal QUBO.  With
``b=Theta(log n)``, transform length ``L=Theta(n/log n)`` and residue width
``k=Theta(log n)``.  The construction uses ``O(L log L k + L k**2) =
O(n log n)`` Boolean variables.  Radix-two equality squares currently give
``O(n log**2 n)`` couplers; replacing them by bounded-degree modular adders is
an independent hardware-mapping refinement.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import itertools
import math
from typing import Callable, Mapping, Sequence


__all__ = [
  "NttMultiplicationEncoding",
  "NttMultiplicationPlan",
  "SparseQubo",
  "build_ntt_multiplication_qubo",
  "plan_ntt_multiplication",
]


def _bounded_unsigned_weights(maximum: int) -> tuple[int, ...]:
  maximum = int(maximum)
  if maximum < 0:
    raise ValueError("bounded word maximum must be nonnegative")
  if maximum == 0:
    return ()
  width = maximum.bit_length()
  prefix = tuple(1 << bit for bit in range(width - 1))
  return prefix + (maximum - sum(prefix),)


def _is_prime(value: int) -> bool:
  """Deterministic Miller--Rabin for the 64-bit planning range."""
  n = int(value)
  if n < 2:
    return False
  small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
  for prime in small:
    if n == prime:
      return True
    if n % prime == 0:
      return False
  if n >= 1 << 64:
    raise ValueError("NTT prime search currently supports values below 2**64")
  odd = n - 1
  shifts = 0
  while odd % 2 == 0:
    shifts += 1
    odd //= 2
  for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
    if base % n == 0:
      continue
    witness = pow(base, odd, n)
    if witness in (1, n - 1):
      continue
    for _ in range(shifts - 1):
      witness = witness * witness % n
      if witness == n - 1:
        break
    else:
      return False
  return True


def _friendly_prime(transform_length: int, lower_bound: int) -> int:
  length = int(transform_length)
  if length < 1 or length & (length - 1):
    raise ValueError("transform length must be a positive power of two")
  if length == 1:
    candidate = max(2, int(lower_bound) + 1)
    while not _is_prime(candidate):
      candidate += 1
    return candidate
  multiplier = max(1, (int(lower_bound) // length) + 1)
  candidate = multiplier * length + 1
  while not _is_prime(candidate):
    candidate += length
  return candidate


def _primitive_root_of_unity(modulus: int, length: int) -> int:
  if length == 1:
    return 1
  exponent = (modulus - 1) // length
  for base in range(2, modulus):
    root = pow(base, exponent, modulus)
    if pow(root, length, modulus) == 1 and pow(
        root, length // 2, modulus
    ) != 1:
      return root
  raise AssertionError("failed to find the promised NTT root")


def _next_power_of_two(value: int) -> int:
  return 1 << max(0, int(value - 1).bit_length())


def _bit_reverse(value: int, width: int) -> int:
  result = 0
  for _ in range(width):
    result = (result << 1) | (value & 1)
    value >>= 1
  return result


@dataclass(frozen=True)
class SparseQubo:
  """Adjacency-list QUBO; semantic variables precede internal variables."""

  variables: tuple[str, ...]
  semantic_variables: int
  offset: int
  linear: tuple[int, ...]
  quadratic: tuple[tuple[int, int, int], ...]

  @property
  def internal_variables(self) -> int:
    return len(self.variables) - self.semantic_variables

  @property
  def nonzero_terms(self) -> int:
    return sum(value != 0 for value in self.linear) + len(self.quadratic)

  @property
  def maximum_absolute_coefficient(self) -> int:
    return max(
      map(abs, (
        self.offset,
        *self.linear,
        *(value for _first, _second, value in self.quadratic),
      )),
      default=0,
    )

  def energy(self, assignment: Mapping[str, int | bool] | Sequence[int | bool]) -> int:
    if isinstance(assignment, Mapping):
      values = tuple(int(bool(assignment[name])) for name in self.variables)
    else:
      if len(assignment) != len(self.variables):
        raise ValueError("QUBO assignment has the wrong width")
      values = tuple(map(lambda value: int(bool(value)), assignment))
    return (
      self.offset
      + sum(coefficient * value for coefficient, value in zip(self.linear, values))
      + sum(
        coefficient * values[first] * values[second]
        for first, second, coefficient in self.quadratic
      )
    )


@dataclass(frozen=True)
class NttMultiplicationPlan:
  first_bits: int
  second_bits: int
  limb_bits: int
  first_limbs: int
  second_limbs: int
  convolution_limbs: int
  transform_length: int
  modulus: int
  root: int
  residue_bits: int
  convolution_bound: int
  estimated_variables: int


@dataclass(frozen=True)
class NttMultiplicationEncoding:
  plan: NttMultiplicationPlan
  qubo: SparseQubo
  first_names: tuple[str, ...]
  second_names: tuple[str, ...]
  output_names: tuple[str, ...]
  _witness_builder: Callable[[int, int], dict[str, int]] = field(
    repr=False, compare=False
  )

  def witness(self, first: int, second: int) -> dict[str, int]:
    if not 0 <= first < 1 << self.plan.first_bits:
      raise ValueError("first operand is out of range")
    if not 0 <= second < 1 << self.plan.second_bits:
      raise ValueError("second operand is out of range")
    return self._witness_builder(int(first), int(second))

  def verify_witness(self, first: int, second: int) -> tuple[bool, str]:
    witness = self.witness(first, second)
    energy = self.qubo.energy(witness)
    if energy != 0:
      return False, f"constructed multiplication witness has energy {energy}"
    product = first * second
    decoded = sum(
      witness[name] << bit for bit, name in enumerate(self.output_names)
    )
    if decoded != product:
      return False, f"output {decoded} differs from product {product}"
    return True, "verified"


@dataclass(frozen=True)
class _Word:
  names: tuple[str, ...]
  weights: tuple[int, ...]
  maximum: int


class _Builder:
  def __init__(self, semantic: Sequence[str]):
    self.variables = list(semantic)
    self.semantic = len(self.variables)
    self._known = set(self.variables)
    self.offset = 0
    self.linear: dict[str, int] = {}
    self.quadratic: dict[tuple[str, str], int] = {}
    self.counter = 0

  def new(self, prefix: str) -> str:
    while True:
      name = f"{prefix}_{self.counter}"
      self.counter += 1
      if name not in self._known:
        self._known.add(name)
        self.variables.append(name)
        return name

  def word(self, prefix: str, maximum: int) -> _Word:
    weights = _bounded_unsigned_weights(maximum)
    return _Word(
      tuple(self.new(f"{prefix}{bit}") for bit in range(len(weights))),
      weights,
      int(maximum),
    )

  @staticmethod
  def terms(word: _Word, scale: int = 1) -> dict[str, int]:
    return {
      name: scale * weight for name, weight in zip(word.names, word.weights)
    }

  def add_square(self, terms: Mapping[str, int], constant: int = 0) -> None:
    merged = {name: int(weight) for name, weight in terms.items() if weight}
    self.offset += int(constant) * int(constant)
    for name, weight in merged.items():
      self.linear[name] = self.linear.get(name, 0) + (
        weight * weight + 2 * int(constant) * weight
      )
    items = tuple(merged.items())
    for index, (first, first_weight) in enumerate(items):
      for second, second_weight in items[index + 1:]:
        pair = tuple(sorted((first, second)))
        self.quadratic[pair] = self.quadratic.get(pair, 0) + (
          2 * first_weight * second_weight
        )

  def add_and(self, first: str, second: str, output: str) -> None:
    pair = tuple(sorted((first, second)))
    self.quadratic[pair] = self.quadratic.get(pair, 0) + 1
    for operand in (first, second):
      pair = tuple(sorted((operand, output)))
      self.quadratic[pair] = self.quadratic.get(pair, 0) - 2
    self.linear[output] = self.linear.get(output, 0) + 3

  def compile(self) -> SparseQubo:
    position = {name: index for index, name in enumerate(self.variables)}
    quadratic = tuple(
      (position[first], position[second], coefficient)
      for (first, second), coefficient in sorted(
        self.quadratic.items(),
        key=lambda item: (position[item[0][0]], position[item[0][1]]),
      )
      if coefficient
    )
    return SparseQubo(
      tuple(self.variables),
      self.semantic,
      self.offset,
      tuple(self.linear.get(name, 0) for name in self.variables),
      quadratic,
    )


def _merge_terms(*items: Mapping[str, int]) -> dict[str, int]:
  result: dict[str, int] = {}
  for item in items:
    for name, coefficient in item.items():
      result[name] = result.get(name, 0) + coefficient
  return {name: coefficient for name, coefficient in result.items() if coefficient}


def _set_word(assignment: dict[str, int], word: _Word, value: int) -> None:
  value = int(value)
  if not 0 <= value <= word.maximum:
    raise AssertionError(f"word value {value} exceeds [0,{word.maximum}]")
  if not word.names:
    if value:
      raise AssertionError("nonzero value assigned to an empty word")
    return
  prefix_maximum = sum(word.weights[:-1])
  final = int(value > prefix_maximum)
  remainder = value - final * word.weights[-1]
  bits = tuple((remainder >> bit) & 1 for bit in range(len(word.names) - 1)) + (
    final,
  )
  if sum(bit * weight for bit, weight in zip(bits, word.weights)) != value:
    raise AssertionError("bounded radix encoder failed")
  for name, bit in zip(word.names, bits):
    previous = assignment.get(name)
    if previous is not None and previous != bit:
      raise AssertionError(f"inconsistent assignment for {name}")
    assignment[name] = bit


def _word_value(assignment: Mapping[str, int], word: _Word) -> int:
  return sum(assignment[name] * weight for name, weight in zip(word.names, word.weights))


def _estimate_wallace_variables(width: int) -> int:
  columns = [width - abs(width - 1 - column) for column in range(2 * width - 1)]
  columns.append(0)
  variables = width * width  # exposed partial-product wires
  for column in range(2 * width):
    while columns[column] > 2:
      columns[column] -= 2
      columns[column + 1] += 1
      variables += 2
  carry = 0
  for column in range(2 * width):
    count = columns[column] + carry
    if count >= 2:
      variables += 2
      carry = 1
    else:
      carry = 0
  return variables


def _candidate_plan(first_bits: int, second_bits: int, limb_bits: int) -> NttMultiplicationPlan:
  base = 1 << limb_bits
  first_limbs = (first_bits + limb_bits - 1) // limb_bits
  second_limbs = (second_bits + limb_bits - 1) // limb_bits
  convolution_limbs = first_limbs + second_limbs - 1
  length = _next_power_of_two(convolution_limbs)
  coefficient_bound = min(first_limbs, second_limbs) * (base - 1) ** 2
  modulus = _friendly_prime(length, coefficient_bound)
  root = _primitive_root_of_unity(modulus, length)
  residue_bits = len(_bounded_unsigned_weights(modulus - 1))
  stages = length.bit_length() - 1
  # Three transforms. Each stage emits L residue bits and approximately L
  # quotient words; exact construction may use fewer bits for small twiddles.
  transform = 3 * 2 * length * residue_bits * stages
  pointwise = length * (
    2 * residue_bits
    + _estimate_wallace_variables(residue_bits)
    + len(_bounded_unsigned_weights(max(0, modulus - 2)))
  )
  coefficient_words = convolution_limbs * len(
    _bounded_unsigned_weights(coefficient_bound)
  )
  output_bits = first_bits + second_bits
  estimated = 2 * output_bits + transform + pointwise + coefficient_words
  return NttMultiplicationPlan(
    first_bits,
    second_bits,
    limb_bits,
    first_limbs,
    second_limbs,
    convolution_limbs,
    length,
    modulus,
    root,
    residue_bits,
    coefficient_bound,
    estimated,
  )


def plan_ntt_multiplication(
    first_bits: int,
    second_bits: int | None = None,
    *,
    limb_bits: int | None = None,
) -> NttMultiplicationPlan:
  """Choose or validate an exact NTT plan without constructing its QUBO."""
  first = int(first_bits)
  second = first if second_bits is None else int(second_bits)
  if first < 1 or second < 1:
    raise ValueError("operand widths must be positive")
  if limb_bits is not None:
    if not 1 <= limb_bits <= max(first, second):
      raise ValueError("limb width is outside the operand range")
    return _candidate_plan(first, second, int(limb_bits))
  maximum = min(max(first, second), max(2, 2 * max(first, second).bit_length()))
  candidates = tuple(
    _candidate_plan(first, second, width) for width in range(1, maximum + 1)
  )
  return min(candidates, key=lambda item: (item.estimated_variables, item.limb_bits))


def build_ntt_multiplication_qubo(
    first_bits: int,
    second_bits: int | None = None,
    *,
    limb_bits: int | None = None,
) -> NttMultiplicationEncoding:
  """Build an exact adjacency-list QUBO for unsigned multiplication."""
  plan = plan_ntt_multiplication(first_bits, second_bits, limb_bits=limb_bits)
  first_names = tuple(f"a{bit}" for bit in range(plan.first_bits))
  second_names = tuple(f"b{bit}" for bit in range(plan.second_bits))
  output_names = tuple(f"z{bit}" for bit in range(plan.first_bits + plan.second_bits))
  builder = _Builder(first_names + second_names + output_names)
  base = 1 << plan.limb_bits
  zero = _Word((), (), 0)

  def semantic_limbs(names: tuple[str, ...], count: int) -> list[_Word]:
    words = []
    for limb in range(count):
      bits = names[limb * plan.limb_bits:(limb + 1) * plan.limb_bits]
      words.append(_Word(bits, tuple(1 << bit for bit in range(len(bits))), sum(1 << bit for bit in range(len(bits)))))
    return words

  first_words = semantic_limbs(first_names, plan.first_limbs)
  second_words = semantic_limbs(second_names, plan.second_limbs)
  coefficient_maxima = tuple(
    sum(
      first_words[left].maximum * second_words[right].maximum
      for left in range(plan.first_limbs)
      for right in range(plan.second_limbs)
      if left + right == column
    )
    for column in range(plan.convolution_limbs)
  )
  coefficient_words = tuple(
    builder.word(f"conv{column}_", maximum)
    for column, maximum in enumerate(coefficient_maxima)
  )

  # Bind uncarried convolution coefficients to the ordinary binary output by
  # local base-B carry equations.
  carry_records = []
  carry = zero
  output_limb_count = (len(output_names) + plan.limb_bits - 1) // plan.limb_bits
  for column in range(output_limb_count):
    coefficient = coefficient_words[column] if column < len(coefficient_words) else zero
    digit_names = output_names[column * plan.limb_bits:(column + 1) * plan.limb_bits]
    digit = _Word(digit_names, tuple(1 << bit for bit in range(len(digit_names))), sum(1 << bit for bit in range(len(digit_names))))
    next_maximum = (coefficient.maximum + carry.maximum) // base
    following = builder.word(f"carry{column + 1}_", next_maximum)
    builder.add_square(_merge_terms(
      builder.terms(coefficient),
      builder.terms(carry),
      builder.terms(digit, -1),
      builder.terms(following, -base),
    ))
    carry_records.append((coefficient, carry, digit, following))
    carry = following
  builder.add_square(builder.terms(carry))

  butterfly_records = []

  def transform(label: str, initial: Sequence[_Word]) -> tuple[_Word, ...]:
    padded = tuple(initial) + (zero,) * (plan.transform_length - len(initial))
    reverse_width = plan.transform_length.bit_length() - 1
    current = tuple(
      padded[_bit_reverse(index, reverse_width)]
      for index in range(plan.transform_length)
    )
    length = 2
    stage = 0
    while length <= plan.transform_length:
      half = length // 2
      stage_root = pow(plan.root, plan.transform_length // length, plan.modulus)
      following = list(current)
      for start in range(0, plan.transform_length, length):
        twiddle = 1
        for offset in range(half):
          left = current[start + offset]
          right = current[start + offset + half]
          plus = builder.word(f"{label}s{stage}p{start + offset}_", plan.modulus - 1)
          minus = builder.word(f"{label}s{stage}m{start + offset}_", plan.modulus - 1)
          plus_q = builder.word(f"{label}s{stage}qp{start + offset}_", twiddle)
          minus_q = builder.word(f"{label}s{stage}qm{start + offset}_", twiddle)
          builder.add_square(_merge_terms(
            builder.terms(left), builder.terms(right, twiddle),
            builder.terms(plus, -1), builder.terms(plus_q, -plan.modulus),
          ))
          builder.add_square(_merge_terms(
            builder.terms(left), builder.terms(right, -twiddle),
            builder.terms(minus, -1), builder.terms(minus_q, plan.modulus),
          ))
          butterfly_records.append((left, right, twiddle, plus, minus, plus_q, minus_q))
          following[start + offset] = plus
          following[start + offset + half] = minus
          twiddle = twiddle * stage_root % plan.modulus
      current = tuple(following)
      stage += 1
      length *= 2
    return current

  first_transform = transform("A", first_words)
  second_transform = transform("B", second_words)
  coefficient_transform = transform("C", coefficient_words)

  gate_records = []

  def add_gate(inputs: Sequence[str | int]) -> tuple[str, str]:
    active = tuple(item for item in inputs if item != 0)
    if len(active) not in (2, 3) or not all(isinstance(item, str) for item in active):
      raise AssertionError("Wallace gate expects two or three variable inputs")
    summed = builder.new("wallace_sum")
    carry_name = builder.new("wallace_carry")
    terms = {str(name): 1 for name in active}
    terms[summed] = terms.get(summed, 0) - 1
    terms[carry_name] = terms.get(carry_name, 0) - 2
    builder.add_square(terms)
    gate_records.append((tuple(map(str, active)), summed, carry_name))
    return summed, carry_name

  def wallace(first: _Word, second: _Word, point: int) -> tuple[str | int, ...]:
    width = plan.residue_bits
    columns: list[list[str | int]] = [[] for _ in range(2 * width + 1)]
    for left, left_name in enumerate(first.names):
      for right, right_name in enumerate(second.names):
        product_name = builder.new(f"point{point}_product")
        builder.add_and(left_name, right_name, product_name)
        gate_records.append(((left_name, right_name), product_name, "AND"))
        columns[left + right].append(product_name)
    for column in range(2 * width):
      while len(columns[column]) > 2:
        inputs = (columns[column].pop(), columns[column].pop(), columns[column].pop())
        summed, carry_name = add_gate(inputs)
        columns[column].append(summed)
        columns[column + 1].append(carry_name)
    outputs: list[str | int] = []
    carry_ref: str | int = 0
    for column in range(2 * width):
      inputs = tuple(columns[column]) + (() if carry_ref == 0 else (carry_ref,))
      if not inputs:
        outputs.append(0)
        carry_ref = 0
      elif len(inputs) == 1:
        outputs.append(inputs[0])
        carry_ref = 0
      else:
        summed, carry_ref = add_gate(inputs)
        outputs.append(summed)
    if carry_ref != 0:
      builder.add_square({str(carry_ref): 1})
    return tuple(outputs)

  point_records = []
  binary_maximum = (1 << plan.residue_bits) - 1
  for point, (left, right, output) in enumerate(zip(
      first_transform, second_transform, coefficient_transform
  )):
    left_binary = builder.word(f"point{point}_left_binary_", binary_maximum)
    right_binary = builder.word(f"point{point}_right_binary_", binary_maximum)
    builder.add_square(_merge_terms(builder.terms(left), builder.terms(left_binary, -1)))
    builder.add_square(_merge_terms(builder.terms(right), builder.terms(right_binary, -1)))
    product_bits = wallace(left_binary, right_binary, point)
    quotient = builder.word(f"point{point}_quotient_", max(0, plan.modulus - 2))
    product_terms = {
      str(name): 1 << bit
      for bit, name in enumerate(product_bits)
      if name != 0
    }
    builder.add_square(_merge_terms(
      product_terms,
      builder.terms(output, -1),
      builder.terms(quotient, -plan.modulus),
    ))
    point_records.append((left, right, output, left_binary, right_binary, product_bits, quotient))

  qubo = builder.compile()

  def witness(first_value: int, second_value: int) -> dict[str, int]:
    assignment: dict[str, int] = {}
    for bit, name in enumerate(first_names):
      assignment[name] = (first_value >> bit) & 1
    for bit, name in enumerate(second_names):
      assignment[name] = (second_value >> bit) & 1
    product_value = first_value * second_value
    for bit, name in enumerate(output_names):
      assignment[name] = (product_value >> bit) & 1

    first_values = tuple(_word_value(assignment, word) for word in first_words)
    second_values = tuple(_word_value(assignment, word) for word in second_words)
    convolution_values = tuple(
      sum(
        first_values[left] * second_values[right]
        for left in range(len(first_values))
        for right in range(len(second_values))
        if left + right == column
      )
      for column in range(plan.convolution_limbs)
    )
    for word, value in zip(coefficient_words, convolution_values):
      _set_word(assignment, word, value)
    for coefficient, incoming, digit, following in carry_records:
      total = _word_value(assignment, coefficient) + _word_value(assignment, incoming)
      digit_value = _word_value(assignment, digit)
      if total % base != digit_value:
        raise AssertionError("constructed carry digit is inconsistent")
      _set_word(assignment, following, total // base)

    for left, right, twiddle, plus, minus, plus_q, minus_q in butterfly_records:
      left_value = _word_value(assignment, left)
      right_value = _word_value(assignment, right)
      plus_raw = left_value + twiddle * right_value
      plus_value = plus_raw % plan.modulus
      minus_raw = left_value - twiddle * right_value
      minus_value = minus_raw % plan.modulus
      _set_word(assignment, plus, plus_value)
      _set_word(assignment, minus, minus_value)
      _set_word(assignment, plus_q, plus_raw // plan.modulus)
      _set_word(assignment, minus_q, (minus_value - minus_raw) // plan.modulus)

    for left, right, _output, left_binary, right_binary, _bits, _quotient in point_records:
      _set_word(assignment, left_binary, _word_value(assignment, left))
      _set_word(assignment, right_binary, _word_value(assignment, right))
    for inputs, summed, carry_name in gate_records:
      if carry_name == "AND":
        assignment[summed] = assignment[inputs[0]] * assignment[inputs[1]]
      else:
        total = sum(assignment[name] for name in inputs)
        assignment[summed] = total & 1
        assignment[carry_name] = total >> 1
    for _left, _right, output, left_binary, right_binary, product_bits, quotient in point_records:
      left_value = _word_value(assignment, left_binary)
      right_value = _word_value(assignment, right_binary)
      product_word = sum(
        (0 if name == 0 else assignment[str(name)]) << bit
        for bit, name in enumerate(product_bits)
      )
      if product_word != left_value * right_value:
        raise AssertionError("Wallace witness does not equal the pointwise product")
      output_value = _word_value(assignment, output)
      difference = product_word - output_value
      if difference % plan.modulus:
        raise AssertionError("NTT pointwise relation is inconsistent")
      _set_word(assignment, quotient, difference // plan.modulus)
    missing = set(qubo.variables) - set(assignment)
    if missing:
      raise AssertionError(f"witness omitted variables {sorted(missing)[:5]!r}")
    return assignment

  return NttMultiplicationEncoding(
    plan,
    qubo,
    first_names,
    second_names,
    output_names,
    witness,
  )
