"""Exact CRT-coordinate multiplication QUBOs with O(n log n) variables.

The flat CRT factoring construction reduces each full operand separately for
every modulus.  The default construction replaces those reductions with one
CRT-idempotent reconstruction equality per exposed integer.  A balanced
product-tree alternative is retained for coefficient/locality experiments;
for an edge whose child modulus is ``m`` it introduces the exact relation

    parent = child + m * quotient,       0 <= child < m.

Leaf multiplications have logarithmic width.  By default their bit products
are exposed directly and collected in one modular equality; optional Wallace
compression gives a less dense local alternative.  Their aggregate variable
cost is O(n log n).  The result is a solver-free exact construction for both
``a*b == z`` and fixed-target ``a*b == N``.

The reconstruction/reduction relations are emitted as linear equality
squares.  That is excellent for variable count but makes the upper levels
dense and gives large coefficients.  Thus the theorem here is O(n log n)
*variables*, not bounded degree or O(n log n) couplers.  Carry-block
realizations are an independent hardware-mapping refinement.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Callable, Mapping, Sequence

from .ntt_multiplication_qubo import (
  SparseQubo,
  _Builder,
  _Word,
  _bounded_unsigned_weights,
  _estimate_wallace_variables,
  _is_prime,
  _merge_terms,
  _set_word,
  _word_value,
)


__all__ = [
  "CrtTreeMultiplicationEncoding",
  "CrtTreeMultiplicationPlan",
  "build_crt_tree_multiplication_qubo",
  "plan_crt_tree_multiplication",
]


def _word_width(maximum: int) -> int:
  return len(_bounded_unsigned_weights(maximum))


def _covering_primes(limit: int) -> tuple[tuple[int, ...], int]:
  """Return the smallest initial prime prefix whose product exceeds limit."""
  if limit < 0:
    raise ValueError("CRT coverage limit must be nonnegative")
  primes: list[int] = []
  product = 1
  candidate = 2
  while product <= limit:
    if _is_prime(candidate):
      primes.append(candidate)
      product *= candidate
    candidate = 3 if candidate == 2 else candidate + 2
  return tuple(primes), product


def _split_primes(primes: Sequence[int]) -> tuple[tuple[int, ...], tuple[int, ...]]:
  """Split a prime sequence into two nearly equal log-product subtrees."""
  if len(primes) < 2:
    raise ValueError("a product-tree split needs at least two leaves")
  logs = tuple(math.log2(prime) for prime in primes)
  total = sum(logs)
  prefix = 0.0
  best_index = 1
  best_error = float("inf")
  for index in range(1, len(primes)):
    prefix += logs[index - 1]
    error = abs(total - 2.0 * prefix)
    if error < best_error:
      best_error = error
      best_index = index
  return tuple(primes[:best_index]), tuple(primes[best_index:])


def _product(values: Sequence[int]) -> int:
  result = 1
  for value in values:
    result *= value
  return result


def _tree_size(parent_maximum: int, primes: Sequence[int], depth: int = 0) -> tuple[int, int]:
  """Count residue/quotient variables and maximum realized edge depth."""
  if len(primes) == 1:
    children = (tuple(primes),)
  else:
    children = _split_primes(primes)
  variables = 0
  maximum_depth = depth
  for child_primes in children:
    modulus = _product(child_primes)
    if modulus > parent_maximum:
      child_maximum = parent_maximum
    else:
      child_maximum = modulus - 1
      variables += _word_width(child_maximum)
      variables += _word_width(parent_maximum // modulus)
      maximum_depth = max(maximum_depth, depth + 1)
    if len(child_primes) > 1:
      following, child_depth = _tree_size(
        child_maximum, child_primes, depth + 1
      )
      variables += following
      maximum_depth = max(maximum_depth, child_depth)
  return variables, maximum_depth


def _tree_leaf_widths(
    parent_maximum: int,
    parent_width: int,
    primes: Sequence[int],
) -> dict[int, int]:
  result: dict[int, int] = {}
  children = (tuple(primes),) if len(primes) == 1 else _split_primes(primes)
  for child_primes in children:
    modulus = _product(child_primes)
    if modulus > parent_maximum:
      child_maximum = parent_maximum
      child_width = parent_width
    else:
      child_maximum = modulus - 1
      child_width = _word_width(child_maximum)
    if len(child_primes) == 1:
      result[child_primes[0]] = child_width
    else:
      result.update(_tree_leaf_widths(
        child_maximum, child_width, child_primes
      ))
  return result


@dataclass(frozen=True)
class CrtTreeMultiplicationPlan:
  first_bits: int
  second_bits: int
  target: int | None
  reduction: str
  leaf_encoding: str
  output_bits: int
  coverage_limit: int
  primes: tuple[int, ...]
  crt_product: int
  leaf_bits: int
  tree_depth: int
  semantic_variables: int
  tree_variables: int
  leaf_variables: int
  estimated_variables: int

  @property
  def fixed_target(self) -> bool:
    return self.target is not None


@dataclass(frozen=True)
class CrtTreeMultiplicationEncoding:
  plan: CrtTreeMultiplicationPlan
  qubo: SparseQubo
  first_names: tuple[str, ...]
  second_names: tuple[str, ...]
  output_names: tuple[str, ...]
  components: Mapping[str, SparseQubo] = field(repr=False, compare=False)
  _witness_builder: Callable[[int, int], dict[str, int]] = field(
    repr=False, compare=False
  )

  def witness(self, first: int, second: int) -> dict[str, int]:
    if not 0 <= first < 1 << self.plan.first_bits:
      raise ValueError("first operand is out of range")
    if not 0 <= second < 1 << self.plan.second_bits:
      raise ValueError("second operand is out of range")
    if self.plan.target is not None and first * second != self.plan.target:
      raise ValueError("the operands do not multiply to the fixed target")
    return self._witness_builder(int(first), int(second))

  def verify_witness(self, first: int, second: int) -> tuple[bool, str]:
    witness = self.witness(first, second)
    energy = self.qubo.energy(witness)
    if energy:
      return False, f"constructed multiplication witness has energy {energy}"
    if self.output_names:
      decoded = sum(
        witness[name] << bit for bit, name in enumerate(self.output_names)
      )
      if decoded != first * second:
        return False, f"output {decoded} differs from product {first * second}"
    return True, "verified"


def plan_crt_tree_multiplication(
    first_bits: int,
    second_bits: int | None = None,
    *,
    target: int | None = None,
    reduction: str = "coordinate",
    leaf_encoding: str = "partial_products",
) -> CrtTreeMultiplicationPlan:
  """Plan an exact balanced-CRT encoding without materializing couplers."""
  first = int(first_bits)
  second = first if second_bits is None else int(second_bits)
  if first < 1 or second < 1:
    raise ValueError("operand widths must be positive")
  if target is not None and int(target) < 0:
    raise ValueError("the fixed target must be nonnegative")
  if reduction not in ("coordinate", "tree"):
    raise ValueError("reduction must be 'coordinate' or 'tree'")
  if leaf_encoding not in ("partial_products", "wallace"):
    raise ValueError("leaf_encoding must be 'partial_products' or 'wallace'")
  fixed = None if target is None else int(target)
  output_bits = first + second
  first_maximum = (1 << first) - 1
  second_maximum = (1 << second) - 1
  product_maximum = first_maximum * second_maximum
  if fixed is None:
    # z is an unconstrained output_bits-bit word.  This dominates the largest
    # possible absolute error |a*b-z|.
    coverage_limit = (1 << output_bits) - 1
  else:
    coverage_limit = max(product_maximum, fixed)
  primes, crt_product = _covering_primes(coverage_limit)

  def coordinate_size() -> int:
    coefficients = tuple(
      (crt_product // prime)
      * pow(crt_product // prime, -1, prime)
      for prime in primes
    )
    sum_maximum = sum(
      coefficient * (prime - 1)
      for coefficient, prime in zip(coefficients, primes)
    )
    return sum(_word_width(prime - 1) for prime in primes) + _word_width(
      sum_maximum // crt_product
    )

  if reduction == "coordinate":
    first_tree = coordinate_size()
    second_tree = coordinate_size()
    first_depth = second_depth = 1
    first_leaf_widths = {
      prime: _word_width(prime - 1) for prime in primes
    }
    second_leaf_widths = dict(first_leaf_widths)
  else:
    first_tree, first_depth = _tree_size(first_maximum, primes)
    second_tree, second_depth = _tree_size(second_maximum, primes)
    first_leaf_widths = _tree_leaf_widths(first_maximum, first, primes)
    second_leaf_widths = _tree_leaf_widths(second_maximum, second, primes)
  tree_variables = first_tree + second_tree
  semantic = first + second
  depths = [first_depth, second_depth]
  if fixed is None:
    output_maximum = (1 << output_bits) - 1
    if reduction == "coordinate":
      output_tree, output_depth = coordinate_size(), 1
    else:
      output_tree, output_depth = _tree_size(output_maximum, primes)
    tree_variables += output_tree
    semantic += output_bits
    depths.append(output_depth)

  leaf_variables = 0
  for prime in primes:
    if leaf_encoding == "partial_products":
      leaf_variables += (
        first_leaf_widths[prime] * second_leaf_widths[prime]
        + _word_width(max(0, prime - 2))
      )
    else:
      width = prime.bit_length()
      leaf_variables += (
        2 * width
        + _estimate_wallace_variables(width)
        + _word_width(max(0, prime - 2))
      )
  return CrtTreeMultiplicationPlan(
    first,
    second,
    fixed,
    reduction,
    leaf_encoding,
    output_bits,
    coverage_limit,
    primes,
    crt_product,
    max(prime.bit_length() for prime in primes),
    max(depths),
    semantic,
    tree_variables,
    leaf_variables,
    semantic + tree_variables + leaf_variables,
  )


def build_crt_tree_multiplication_qubo(
    first_bits: int,
    second_bits: int | None = None,
    *,
    target: int | None = None,
    reduction: str = "coordinate",
    leaf_encoding: str = "partial_products",
) -> CrtTreeMultiplicationEncoding:
  """Build the exact sparse QUBO described by :func:`plan_crt_tree_multiplication`."""
  plan = plan_crt_tree_multiplication(
    first_bits, second_bits, target=target, reduction=reduction,
    leaf_encoding=leaf_encoding,
  )
  first_names = tuple(f"a{bit}" for bit in range(plan.first_bits))
  second_names = tuple(f"b{bit}" for bit in range(plan.second_bits))
  output_names = () if plan.fixed_target else tuple(
    f"z{bit}" for bit in range(plan.output_bits)
  )
  builder = _Builder(first_names + second_names + output_names)

  def semantic_word(names: Sequence[str]) -> _Word:
    weights = tuple(1 << bit for bit in range(len(names)))
    return _Word(tuple(names), weights, sum(weights))

  edge_records: list[tuple[_Word, _Word, _Word, int]] = []
  coordinate_records: list[
    tuple[_Word, tuple[tuple[int, _Word], ...], _Word, int]
  ] = []

  def make_tree(label: str, root: _Word) -> dict[int, _Word]:
    leaves: dict[int, _Word] = {}

    def descend(parent: _Word, primes: tuple[int, ...], depth: int) -> None:
      children = (primes,) if len(primes) == 1 else _split_primes(primes)
      for branch, child_primes in enumerate(children):
        modulus = _product(child_primes)
        if modulus > parent.maximum:
          child = parent
        else:
          child = builder.word(
            f"{label}_d{depth}_b{branch}_r_", modulus - 1
          )
          quotient = builder.word(
            f"{label}_d{depth}_b{branch}_q_",
            parent.maximum // modulus,
          )
          builder.add_square(_merge_terms(
            builder.terms(parent),
            builder.terms(child, -1),
            builder.terms(quotient, -modulus),
          ))
          edge_records.append((parent, child, quotient, modulus))
        if len(child_primes) == 1:
          leaves[child_primes[0]] = child
        else:
          descend(child, child_primes, depth + 1)

    descend(root, plan.primes, 0)
    return leaves

  def make_coordinates(label: str, root: _Word) -> dict[int, _Word]:
    leaves = {
      prime: builder.word(f"{label}_p{prime}_r_", prime - 1)
      for prime in plan.primes
    }
    coefficients = tuple(
      (plan.crt_product // prime)
      * pow(plan.crt_product // prime, -1, prime)
      for prime in plan.primes
    )
    sum_maximum = sum(
      coefficient * (prime - 1)
      for coefficient, prime in zip(coefficients, plan.primes)
    )
    quotient = builder.word(
      f"{label}_crt_quotient_", sum_maximum // plan.crt_product
    )
    leaf_terms = {
      name: -coefficient * weight
      for coefficient, prime in zip(coefficients, plan.primes)
      for name, weight in zip(leaves[prime].names, leaves[prime].weights)
    }
    builder.add_square(_merge_terms(
      builder.terms(root),
      leaf_terms,
      builder.terms(quotient, plan.crt_product),
    ))
    coordinate_records.append((
      root,
      tuple((coefficient, leaves[prime]) for coefficient, prime in zip(
        coefficients, plan.primes
      )),
      quotient,
      plan.crt_product,
    ))
    return leaves

  first_root = semantic_word(first_names)
  second_root = semantic_word(second_names)
  make_remainders = make_coordinates if plan.reduction == "coordinate" else make_tree
  first_leaves = make_remainders("A", first_root)
  second_leaves = make_remainders("B", second_root)
  output_leaves = (
    {} if plan.fixed_target else make_remainders("Z", semantic_word(output_names))
  )
  reconstruction_snapshot = (
    builder.offset,
    dict(builder.linear),
    dict(builder.quadratic),
  )

  gate_records: list[tuple[tuple[str, ...], str, str]] = []

  def add_gate(inputs: Sequence[str]) -> tuple[str, str]:
    summed = builder.new("wallace_sum")
    carry = builder.new("wallace_carry")
    terms = {name: 1 for name in inputs}
    terms[summed] = -1
    terms[carry] = -2
    builder.add_square(terms)
    gate_records.append((tuple(inputs), summed, carry))
    return summed, carry

  def wallace(first: _Word, second: _Word, label: str) -> tuple[str | int, ...]:
    width = len(first.names)
    columns: list[list[str]] = [[] for _ in range(2 * width + 1)]
    for left, left_name in enumerate(first.names):
      for right, right_name in enumerate(second.names):
        product_name = builder.new(f"{label}_product")
        builder.add_and(left_name, right_name, product_name)
        gate_records.append(((left_name, right_name), product_name, "AND"))
        columns[left + right].append(product_name)
    for column in range(2 * width):
      while len(columns[column]) > 2:
        inputs = (columns[column].pop(), columns[column].pop(), columns[column].pop())
        summed, carry = add_gate(inputs)
        columns[column].append(summed)
        columns[column + 1].append(carry)
    outputs: list[str | int] = []
    incoming: str | int = 0
    for column in range(2 * width):
      inputs = tuple(columns[column]) + (() if incoming == 0 else (str(incoming),))
      if not inputs:
        outputs.append(0)
        incoming = 0
      elif len(inputs) == 1:
        outputs.append(inputs[0])
        incoming = 0
      else:
        summed, incoming = add_gate(inputs)
        outputs.append(summed)
    if incoming != 0:
      builder.add_square({str(incoming): 1})
    return tuple(outputs)

  leaf_records = []
  for prime in plan.primes:
    first_binary = second_binary = None
    if plan.leaf_encoding == "wallace":
      width = prime.bit_length()
      binary_maximum = (1 << width) - 1
      first_binary = builder.word(f"p{prime}_A_binary_", binary_maximum)
      second_binary = builder.word(f"p{prime}_B_binary_", binary_maximum)
      builder.add_square(_merge_terms(
        builder.terms(first_leaves[prime]),
        builder.terms(first_binary, -1),
      ))
      builder.add_square(_merge_terms(
        builder.terms(second_leaves[prime]),
        builder.terms(second_binary, -1),
      ))
      product_bits = wallace(first_binary, second_binary, f"p{prime}")
      product_terms = {
        str(name): 1 << bit
        for bit, name in enumerate(product_bits)
        if name != 0
      }
    else:
      product_bits = ()
      product_terms: dict[str, int] = {}
      for left_name, left_weight in zip(
          first_leaves[prime].names, first_leaves[prime].weights
      ):
        for right_name, right_weight in zip(
            second_leaves[prime].names, second_leaves[prime].weights
        ):
          product_name = builder.new(f"p{prime}_product")
          builder.add_and(left_name, right_name, product_name)
          gate_records.append(((left_name, right_name), product_name, "AND"))
          product_terms[product_name] = left_weight * right_weight
    quotient = builder.word(f"p{prime}_quotient_", max(0, prime - 2))
    if plan.fixed_target:
      remainder_word = None
      remainder = int(plan.target) % prime
      relation = _merge_terms(
        product_terms,
        builder.terms(quotient, -prime),
      )
      builder.add_square(relation, -remainder)
    else:
      remainder_word = output_leaves[prime]
      remainder = None
      builder.add_square(_merge_terms(
        product_terms,
        builder.terms(remainder_word, -1),
        builder.terms(quotient, -prime),
      ))
    leaf_records.append((
      prime,
      first_leaves[prime], second_leaves[prime], remainder_word, remainder,
      first_binary, second_binary, product_bits, quotient,
    ))

  qubo = builder.compile()
  if len(qubo.variables) != plan.estimated_variables:
    raise AssertionError(
      f"planner counted {plan.estimated_variables} variables but builder made "
      f"{len(qubo.variables)}"
    )

  def compile_component(offset, linear, quadratic) -> SparseQubo:
    position = {name: index for index, name in enumerate(builder.variables)}
    return SparseQubo(
      tuple(builder.variables),
      builder.semantic,
      int(offset),
      tuple(int(linear.get(name, 0)) for name in builder.variables),
      tuple(
        (position[first], position[second], int(coefficient))
        for (first, second), coefficient in sorted(
          quadratic.items(),
          key=lambda item: (
            position[item[0][0]], position[item[0][1]]
          ),
        )
        if coefficient
      ),
    )

  reconstruction_offset, reconstruction_linear, reconstruction_quadratic = (
    reconstruction_snapshot
  )
  leaf_linear = {
    name: builder.linear.get(name, 0) - reconstruction_linear.get(name, 0)
    for name in set(builder.linear) | set(reconstruction_linear)
    if builder.linear.get(name, 0) - reconstruction_linear.get(name, 0)
  }
  leaf_quadratic = {
    pair: builder.quadratic.get(pair, 0) - reconstruction_quadratic.get(pair, 0)
    for pair in set(builder.quadratic) | set(reconstruction_quadratic)
    if builder.quadratic.get(pair, 0) - reconstruction_quadratic.get(pair, 0)
  }
  components = {
    "reconstruction": compile_component(
      reconstruction_offset,
      reconstruction_linear,
      reconstruction_quadratic,
    ),
    "leaf_multiplication": compile_component(
      builder.offset - reconstruction_offset,
      leaf_linear,
      leaf_quadratic,
    ),
  }

  def witness(first_value: int, second_value: int) -> dict[str, int]:
    assignment: dict[str, int] = {}
    for bit, name in enumerate(first_names):
      assignment[name] = (first_value >> bit) & 1
    for bit, name in enumerate(second_names):
      assignment[name] = (second_value >> bit) & 1
    product_value = first_value * second_value
    for bit, name in enumerate(output_names):
      assignment[name] = (product_value >> bit) & 1

    for parent, child, quotient, modulus in edge_records:
      parent_value = _word_value(assignment, parent)
      _set_word(assignment, child, parent_value % modulus)
      _set_word(assignment, quotient, parent_value // modulus)

    for root, leaves, quotient, modulus in coordinate_records:
      root_value = _word_value(assignment, root)
      reconstructed = 0
      for coefficient, leaf in leaves:
        prime = leaf.maximum + 1
        leaf_value = root_value % prime
        _set_word(assignment, leaf, leaf_value)
        reconstructed += coefficient * leaf_value
      difference = reconstructed - root_value
      if difference < 0 or difference % modulus:
        raise AssertionError("CRT coordinate reconstruction is inconsistent")
      _set_word(assignment, quotient, difference // modulus)

    for (
      _prime, first_leaf, second_leaf, _remainder_word, _remainder,
      first_binary, second_binary, _product_bits, _quotient,
    ) in leaf_records:
      if first_binary is not None:
        _set_word(assignment, first_binary, _word_value(assignment, first_leaf))
        _set_word(assignment, second_binary, _word_value(assignment, second_leaf))

    for inputs, summed, carry in gate_records:
      if carry == "AND":
        assignment[summed] = assignment[inputs[0]] * assignment[inputs[1]]
      else:
        total = sum(assignment[name] for name in inputs)
        assignment[summed] = total & 1
        assignment[carry] = total >> 1

    for (
      prime, _first_leaf, _second_leaf, remainder_word, remainder,
      first_binary, second_binary, product_bits, quotient,
    ) in leaf_records:
      first_residue = _word_value(
        assignment, _first_leaf if first_binary is None else first_binary
      )
      second_residue = _word_value(
        assignment, _second_leaf if second_binary is None else second_binary
      )
      if first_binary is None:
        product_word = first_residue * second_residue
      else:
        product_word = sum(
          (0 if name == 0 else assignment[str(name)]) << bit
          for bit, name in enumerate(product_bits)
        )
      if product_word != first_residue * second_residue:
        raise AssertionError("Wallace witness differs from the residue product")
      output_residue = (
        int(remainder) if remainder_word is None
        else _word_value(assignment, remainder_word)
      )
      difference = product_word - output_residue
      if difference < 0 or difference % prime:
        raise AssertionError("leaf modular multiplication is inconsistent")
      _set_word(assignment, quotient, difference // prime)

    missing = set(qubo.variables) - set(assignment)
    if missing:
      raise AssertionError(f"witness omitted variables {sorted(missing)[:5]!r}")
    return assignment

  return CrtTreeMultiplicationEncoding(
    plan,
    qubo,
    first_names,
    second_names,
    output_names,
    components,
    witness,
  )
