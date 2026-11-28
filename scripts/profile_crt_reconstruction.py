#!/usr/bin/env python3
"""Profile CRT reconstruction separately from modular leaf multiplication."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
  sys.path.insert(0, str(ROOT))

from compiler.crt_tree_multiplication_qubo import (
  _product,
  _split_primes,
  build_crt_tree_multiplication_qubo,
  plan_crt_tree_multiplication,
)
from compiler.ntt_multiplication_qubo import _bounded_unsigned_weights


DEFAULT_MEASURED_BITS = (8, 16, 32, 64, 128)
DEFAULT_PLANNED_BITS = (64, 128, 256, 512, 1024, 2048, 4096)


def _atomic_write(path: Path, contents: str) -> None:
  path.parent.mkdir(parents=True, exist_ok=True)
  temporary = path.with_suffix(path.suffix + ".tmp")
  temporary.write_text(contents, encoding="utf-8")
  temporary.replace(path)


def _variable_class(name: str) -> str:
  if name.startswith(("a", "b", "z")) and name[1:].isdigit():
    return "semantic"
  if "_quotient_" in name or "_q_" in name:
    return "quotient"
  if name.startswith(("A_", "B_", "Z_")):
    return "residue_or_tree"
  return "leaf_internal"


def component_metrics(qubo) -> dict:
  active = {
    index for index, coefficient in enumerate(qubo.linear) if coefficient
  }
  degrees = {}
  values = [abs(int(value)) for value in qubo.linear if value]
  top = [
    (abs(int(value)), [qubo.variables[index]], int(value))
    for index, value in enumerate(qubo.linear) if value
  ]
  for first, second, coefficient in qubo.quadratic:
    active.update((first, second))
    degrees[first] = degrees.get(first, 0) + 1
    degrees[second] = degrees.get(second, 0) + 1
    values.append(abs(int(coefficient)))
    top.append((
      abs(int(coefficient)),
      [qubo.variables[first], qubo.variables[second]],
      int(coefficient),
    ))
  active_count = len(active)
  possible = active_count * (active_count - 1) // 2
  classes = {}
  for index in active:
    name = _variable_class(qubo.variables[index])
    classes[name] = classes.get(name, 0) + 1
  return {
    "active_variables": active_count,
    "active_variable_classes": classes,
    "linear_terms": sum(value != 0 for value in qubo.linear),
    "quadratic_terms": len(qubo.quadratic),
    "quadratic_density": len(qubo.quadratic) / max(1, possible),
    "maximum_degree": max(degrees.values(), default=0),
    "maximum_absolute_coefficient_excluding_offset": max(values, default=0),
    "coefficient_bits": max(values, default=0).bit_length(),
    "offset": int(qubo.offset),
    "top_terms": [
      {"variables": names, "coefficient": coefficient}
      for _magnitude, names, coefficient in sorted(top, reverse=True)[:8]
    ],
  }


def measured_case(total_bits: int, reduction: str) -> dict:
  factor_bits = int(total_bits) // 2
  encoding = build_crt_tree_multiplication_qubo(
    factor_bits,
    factor_bits,
    target=(1 << int(total_bits)) - 1,
    reduction=reduction,
  )
  return {
    "total_product_bits": int(total_bits),
    "factor_bits": factor_bits,
    "reduction": reduction,
    "primes": len(encoding.plan.primes),
    "maximum_prime": max(encoding.plan.primes),
    "total_variables": len(encoding.qubo.variables),
    "total_maxQ": max(
      max(map(abs, encoding.qubo.linear), default=0),
      max((abs(value) for _a, _b, value in encoding.qubo.quadratic), default=0),
    ),
    "components": {
      name: component_metrics(component)
      for name, component in encoding.components.items()
    },
  }


def coordinate_projection(total_bits: int) -> dict:
  """Exact structural profile of the two fixed-target coordinate squares."""
  total_bits = int(total_bits)
  factor_bits = total_bits // 2
  plan = plan_crt_tree_multiplication(
    factor_bits, factor_bits, target=(1 << total_bits) - 1,
    reduction="coordinate",
  )
  product = plan.crt_product
  coefficients = tuple(
    (product // prime) * pow(product // prime, -1, prime)
    for prime in plan.primes
  )
  sum_maximum = sum(
    coefficient * (prime - 1)
    for coefficient, prime in zip(coefficients, plan.primes)
  )
  weights = list(_bounded_unsigned_weights((1 << factor_bits) - 1))
  for coefficient, prime in zip(coefficients, plan.primes):
    weights.extend(
      coefficient * weight
      for weight in _bounded_unsigned_weights(prime - 1)
    )
  weights.extend(
    product * weight
    for weight in _bounded_unsigned_weights(sum_maximum // product)
  )
  magnitudes = sorted(map(abs, weights), reverse=True)
  bit_occurrences = sum(abs(weight).bit_count() for weight in weights)
  maximum = max(
    magnitudes[0] ** 2,
    2 * magnitudes[0] * magnitudes[1] if len(magnitudes) > 1 else 0,
  )
  one_square_variables = len(weights)
  one_square_quadratic = one_square_variables * (one_square_variables - 1) // 2
  # An exact column formulation uses one signed carry per coefficient bit.
  # Offset it by B=m+1 and encode the range 0..2B in binary.  This replaces
  # exponential CRT coefficients by O(log m)-bit carry words.  It is not a
  # constant-coefficient gate compilation: the carry weights reach O(m).
  carry_offset = one_square_variables + 1
  carry_word_bits = len(_bounded_unsigned_weights(2 * carry_offset))
  carry_columns = (
    max(magnitudes, default=0).bit_length()
    + carry_offset.bit_length()
    + 1
  )
  binary_carry_variables = 2 * (carry_columns - 1) * carry_word_bits
  # Each squared column has term weights at most 2B and constant at most B;
  # a carry appears in two adjacent columns.  This conservative primitive
  # integer bound includes coefficient accumulation.
  binary_carry_maxQ_upper_bound = 16 * carry_offset * carry_offset
  # Unique-coupler upper bound: semantic pairs, semantic/carry incidences,
  # and current/next carry-word pairs, for both factor equalities.
  binary_carry_quadratic_upper_bound = 2 * (
    one_square_quadratic
    + 2 * bit_occurrences * carry_word_bits
    + carry_columns * (2 * carry_word_bits) * (2 * carry_word_bits - 1) // 2
  )
  compact_leaf_projection = 2 * sum(
    prime.bit_length() for prime in plan.primes
  )
  return {
    "total_product_bits": total_bits,
    "factor_bits": factor_bits,
    "primes": len(plan.primes),
    "maximum_prime": max(plan.primes),
    "crt_product_bits": product.bit_length(),
    "reconstruction_variables": 2 * one_square_variables,
    "reconstruction_quadratic_terms": 2 * one_square_quadratic,
    "reconstruction_maxQ": maximum,
    "reconstruction_coefficient_bits": maximum.bit_length(),
    "one_square_clique_size": one_square_variables,
    "one_square_density": 1.0,
    "carry_input_bit_occurrences": 2 * bit_occurrences,
    "carry_incidence_per_product_bit": 2 * bit_occurrences / total_bits,
    "binary_carry_columns": carry_columns,
    "binary_carry_word_bits": carry_word_bits,
    "binary_carry_variables": binary_carry_variables,
    "binary_carry_quadratic_terms_upper_bound": (
      binary_carry_quadratic_upper_bound
    ),
    "binary_carry_maxQ_upper_bound": binary_carry_maxQ_upper_bound,
    "binary_carry_coefficient_bits_upper_bound": (
      binary_carry_maxQ_upper_bound.bit_length()
    ),
    "ordinary_leaf_variables": plan.leaf_variables,
    "conditional_compact_leaf_variables": compact_leaf_projection,
    "ordinary_total_variables": plan.estimated_variables,
    "conditional_compact_total_variables": (
      plan.semantic_variables + plan.tree_variables + compact_leaf_projection
    ),
    "ordinary_binary_carry_total_variables": (
      plan.estimated_variables + binary_carry_variables
    ),
    "conditional_compact_binary_carry_total_variables": (
      plan.semantic_variables + plan.tree_variables + compact_leaf_projection
      + binary_carry_variables
    ),
    "qualification": (
      "compact total is conditional on verified O(log p) leaves for every "
      "selected prime; it does not repair reconstruction coefficients"
    ),
  }


def rectangular_carry_projection(total_bits: int, block_width: int) -> dict:
  """Project adjacent-column carry blocks for the flat CRT equalities.

  A width-``b`` block replaces ``b`` radix-2 carry equations by

  ``d_t + sum(2**r * column[t*b+r]) - 2**b*d_(t+1) = 0``.

  The projection deliberately leaves height slicing separate.  Dense CRT
  constants have a quadratic number of coefficient-bit incidences, so a
  fixed height cap would turn those incidences into a quadratic number of
  constant-size rectangles.  Width blocking alone retains the
  quasi-linear carry-variable bound, but does not give constant precision.
  """
  if not isinstance(block_width, int) or block_width < 1:
    raise ValueError("block_width must be a positive integer")
  base = coordinate_projection(total_bits)
  columns = int(base["binary_carry_columns"])
  word_bits = int(base["binary_carry_word_bits"])
  block_count = (columns + block_width - 1) // block_width
  boundaries = max(0, block_count - 1)
  carry_variables = 2 * boundaries * word_bits

  # At b=1 this is exactly the conservative column-carry bound above.
  # Every additional digit in a block doubles the largest affine weight,
  # hence can multiply a squared-penalty coefficient by four.
  coefficient_bound = (
    int(base["binary_carry_maxQ_upper_bound"])
    * (1 << (2 * (block_width - 1)))
  )
  one_square_variables = int(base["one_square_clique_size"])
  one_square_quadratic = (
    one_square_variables * (one_square_variables - 1) // 2
  )
  bit_occurrences = int(base["carry_input_bit_occurrences"]) // 2
  carry_pair_bound = (2 * word_bits) * (2 * word_bits - 1) // 2
  quadratic_bound = 2 * (
    one_square_quadratic
    + 2 * bit_occurrences * word_bits
    + block_count * carry_pair_bound
  )
  return {
    "total_product_bits": int(total_bits),
    "block_width": block_width,
    "blocks_per_equality": block_count,
    "carry_word_bits": word_bits,
    "carry_variables": carry_variables,
    "coefficient_upper_bound": coefficient_bound,
    "coefficient_bits_upper_bound": coefficient_bound.bit_length(),
    "quadratic_terms_upper_bound": quadratic_bound,
    "input_bit_occurrences": int(base["carry_input_bit_occurrences"]),
    "qualification": (
      "width-block projection only; a fixed height cap bounds local "
      "precision but requires at least input_bit_occurrences/(width*height) "
      "rectangles before any subsequent reduction network"
    ),
  }


def tree_carry_projection(total_bits: int) -> dict:
  """Count weighted bit incidences in all product-tree edge relations.

  This is not a finished carry QUBO count.  It is the correct input-size
  measure for a conventional bit-level carry/carry-save compilation: a
  weighted Boolean occurrence contributes once for every set bit of its
  magnitude.  Signed subtraction may require additional sign/borrow logic.
  """
  total_bits = int(total_bits)
  factor_bits = total_bits // 2
  plan = plan_crt_tree_multiplication(
    factor_bits, factor_bits, target=(1 << total_bits) - 1,
    reduction="tree",
  )

  def descend(parent_maximum: int, primes) -> tuple[int, int, int, int]:
    relations = weighted_variables = bit_occurrences = maximum_width = 0
    children = (tuple(primes),) if len(primes) == 1 else _split_primes(primes)
    for child_primes in children:
      modulus = _product(child_primes)
      if modulus > parent_maximum:
        child_maximum = parent_maximum
      else:
        child_maximum = modulus - 1
        quotient_maximum = parent_maximum // modulus
        weights = (
          *_bounded_unsigned_weights(parent_maximum),
          *_bounded_unsigned_weights(child_maximum),
          *(modulus * weight for weight in _bounded_unsigned_weights(
            quotient_maximum
          )),
        )
        relations += 1
        weighted_variables += len(weights)
        bit_occurrences += sum(abs(weight).bit_count() for weight in weights)
        maximum_width = max(
          maximum_width, max(map(abs, weights), default=0).bit_length()
        )
      if len(child_primes) > 1:
        following = descend(child_maximum, child_primes)
        relations += following[0]
        weighted_variables += following[1]
        bit_occurrences += following[2]
        maximum_width = max(maximum_width, following[3])
    return relations, weighted_variables, bit_occurrences, maximum_width

  relation_count, weighted_variables, bit_occurrences, maximum_width = descend(
    (1 << factor_bits) - 1, plan.primes
  )
  compact_leaf_projection = 2 * sum(
    prime.bit_length() for prime in plan.primes
  )
  return {
    "total_product_bits": total_bits,
    "factor_bits": factor_bits,
    "primes": len(plan.primes),
    "relations": 2 * relation_count,
    "weighted_variable_uses": 2 * weighted_variables,
    "carry_input_bit_occurrences": 2 * bit_occurrences,
    "carry_incidence_per_product_bit": 2 * bit_occurrences / total_bits,
    "maximum_relation_width": maximum_width,
    "ordinary_tree_variables": plan.estimated_variables,
    "conditional_compact_tree_variables_before_carries": (
      plan.semantic_variables + plan.tree_variables + compact_leaf_projection
    ),
    "qualification": (
      "bit occurrences measure conventional carry-network input size; they "
      "are not a proof that this many or fewer QUBO auxiliaries suffice"
    ),
  }


def _naf_weight(value: int) -> int:
  """Return the number of nonzero digits in the canonical NAF of value."""
  value = abs(int(value))
  weight = 0
  while value:
    if value & 1:
      digit = 2 - (value & 3)
      value -= digit
      weight += 1
    value //= 2
  return weight


def _signed_digits(
    value: int, *, naf: bool, centered_prefix: bool = False,
) -> tuple[tuple[int, int], ...]:
  """Return nonzero little-endian signed-binary digits of ``value``."""
  if naf and centered_prefix:
    raise ValueError("choose either NAF or centered-prefix digits")
  original = int(value)
  if centered_prefix:
    # q_j is the nearest integer to original/2**j (ties away from zero).
    # Then d_j=q_j-2*q_(j+1) lies in {-1,0,1}, and the low-j prefix
    # original-2**j*q_j is a minimum-absolute representative modulo 2**j.
    def nearest_quotient(bit: int) -> int:
      if bit == 0:
        return original
      magnitude = (abs(original) + (1 << (bit - 1))) >> bit
      return -magnitude if original < 0 else magnitude

    digits = []
    bit = 0
    quotient = original
    while quotient:
      following = nearest_quotient(bit + 1)
      digit = quotient - 2 * following
      if digit not in (-1, 0, 1):
        raise AssertionError("centered-prefix recoding left signed binary")
      if digit:
        digits.append((bit, digit))
      quotient = following
      bit += 1
    return tuple(digits)
  sign = -1 if value < 0 else 1
  value = abs(int(value))
  digits = []
  bit = 0
  while value:
    if value & 1:
      digit = 2 - (value & 3) if naf else 1
      digits.append((bit, sign * digit))
      value -= digit
    value //= 2
    bit += 1
  return tuple(digits)


def _carry_digit_profile(
    weights: tuple[int, ...], *, naf: bool, centered_prefix: bool = False,
) -> dict:
  """Measure digit incidence and exact independent-variable prefix bounds."""
  encoded = tuple(
    _signed_digits(weight, naf=naf, centered_prefix=centered_prefix)
    for weight in weights
  )
  width = max(
    (bit + 1 for digits in encoded for bit, _digit in digits), default=0
  )
  positive_heights = [0] * width
  negative_heights = [0] * width
  lower_numerators = [0] * (width + 1)
  upper_numerators = [0] * (width + 1)
  for digits in encoded:
    by_bit = dict(digits)
    prefix = 0
    for bit, digit in digits:
      if digit > 0:
        positive_heights[bit] += 1
      else:
        negative_heights[bit] += 1
    for boundary in range(1, width + 1):
      prefix += by_bit.get(boundary - 1, 0) << (boundary - 1)
      if prefix < 0:
        lower_numerators[boundary] += prefix
      else:
        upper_numerators[boundary] += prefix
  lower = []
  upper = []
  for boundary in range(width + 1):
    scale = 1 << boundary
    lower.append(lower_numerators[boundary] // scale)
    upper.append((upper_numerators[boundary] + scale - 1) // scale)
  spans = [high - low for low, high in zip(lower, upper)]
  maximum_abs_carry = max(
    (max(abs(low), abs(high)) for low, high in zip(lower, upper)),
    default=0,
  )
  maximum_span = max(spans, default=0)
  return {
    "digits": sum(map(len, encoded)),
    "columns": width,
    "maximum_positive_column_height": max(positive_heights, default=0),
    "maximum_negative_column_height": max(negative_heights, default=0),
    "maximum_total_column_height": max(
      (positive + negative for positive, negative in zip(
        positive_heights, negative_heights
      )),
      default=0,
    ),
    "maximum_abs_carry_bound": maximum_abs_carry,
    "maximum_carry_span": maximum_span,
    "carry_word_bits": maximum_span.bit_length(),
    # Match the earlier conservative squared-column normalization while
    # replacing its global m+1 range by the measured prefix-span bound.
    "coefficient_upper_bound": 16 * max(1, maximum_span) ** 2,
    "coefficient_bits_upper_bound": (
      16 * max(1, maximum_span) ** 2
    ).bit_length(),
  }


def coordinate_signed_digit_projection(total_bits: int) -> dict:
  """Compare ordinary binary and canonical NAF digits for one CRT equality."""
  total_bits = int(total_bits)
  factor_bits = total_bits // 2
  plan = plan_crt_tree_multiplication(
    factor_bits, factor_bits, target=(1 << total_bits) - 1,
    reduction="coordinate",
  )
  product = plan.crt_product
  coefficients = tuple(
    (product // prime) * pow(product // prime, -1, prime)
    for prime in plan.primes
  )
  sum_maximum = sum(
    coefficient * (prime - 1)
    for coefficient, prime in zip(coefficients, plan.primes)
  )
  weights = list(_bounded_unsigned_weights((1 << factor_bits) - 1))
  for coefficient, prime in zip(coefficients, plan.primes):
    weights.extend(
      -coefficient * weight
      for weight in _bounded_unsigned_weights(prime - 1)
    )
  weights.extend(
    product * weight
    for weight in _bounded_unsigned_weights(sum_maximum // product)
  )
  binary = _carry_digit_profile(tuple(weights), naf=False)
  naf = _carry_digit_profile(tuple(weights), naf=True)
  centered = _carry_digit_profile(
    tuple(weights), naf=False, centered_prefix=True
  )
  return {
    "total_product_bits": total_bits,
    "factor_bits": factor_bits,
    "weighted_variables_per_equality": len(weights),
    "binary": binary,
    "naf": naf,
    "centered_prefix": centered,
    "digit_reduction_fraction": 1 - naf["digits"] / binary["digits"],
    "qualification": (
      "exact digit and independent-variable prefix bounds for the current "
      "flat CRT plan; centered-prefix digits minimize each fixed "
      "coefficient's absolute prefix at every bit boundary; coefficient "
      "values remain conservative QUBO bounds"
    ),
  }


def tree_signed_digit_projection(total_bits: int) -> dict:
  """Estimate a node-local NAF shift/add realization of the CRT tree.

  Every tree edge has the form ``parent = child + modulus * quotient``.
  NAF gives a concrete single-constant multiplier for that edge.  This is an
  arithmetic-circuit upper-bound estimate, not a QUBO auxiliary count: it
  counts word additions and conservative full-width bit-adder sites.  Inputs
  at different edges are independent, so this deliberately assumes no
  cross-edge multiple-constant-multiplication sharing.
  """
  total_bits = int(total_bits)
  factor_bits = total_bits // 2
  plan = plan_crt_tree_multiplication(
    factor_bits, factor_bits, target=(1 << total_bits) - 1,
    reduction="tree",
  )

  def descend(parent_maximum: int, primes) -> tuple[int, int, int, int, int]:
    relations = word_additions = bit_adder_sites = 0
    binary_digits = naf_digits = 0
    children = (tuple(primes),) if len(primes) == 1 else _split_primes(primes)
    for child_primes in children:
      modulus = _product(child_primes)
      if modulus > parent_maximum:
        child_maximum = parent_maximum
      else:
        child_maximum = modulus - 1
        relation_width = parent_maximum.bit_length()
        popcount = modulus.bit_count()
        signed_weight = _naf_weight(modulus)
        # Form modulus*quotient from shifted copies, then add the child.
        additions = max(0, signed_weight - 1) + 1
        relations += 1
        word_additions += additions
        bit_adder_sites += additions * relation_width
        binary_digits += popcount
        naf_digits += signed_weight
      if len(child_primes) > 1:
        following = descend(child_maximum, child_primes)
        relations += following[0]
        word_additions += following[1]
        bit_adder_sites += following[2]
        binary_digits += following[3]
        naf_digits += following[4]
    return relations, word_additions, bit_adder_sites, binary_digits, naf_digits

  relation_count, word_additions, bit_adder_sites, binary_digits, naf_digits = (
    descend((1 << factor_bits) - 1, plan.primes)
  )
  return {
    "total_product_bits": total_bits,
    "factor_bits": factor_bits,
    "primes": len(plan.primes),
    "relations": 2 * relation_count,
    "binary_constant_digits": 2 * binary_digits,
    "naf_constant_digits": 2 * naf_digits,
    "naf_word_additions": 2 * word_additions,
    "naf_bit_adder_sites_upper_bound": 2 * bit_adder_sites,
    "qualification": (
      "node-local NAF/SCM upper bound only; it is not a QUBO count and "
      "standard MCM cannot share across independent quotient inputs"
    ),
  }


def render_text(payload: dict) -> str:
  rows = [
    "# CRT reconstruction component profile",
    "# measured rows: bits reduction reconstruction_vars/quadratic/maxQ/coefbits/density",
  ]
  for row in payload["measured"]:
    item = row["components"]["reconstruction"]
    rows.append(
      f"measured bits={row['total_product_bits']} reduction={row['reduction']} "
      f"reconstruction={item['active_variables']}/"
      f"{item['quadratic_terms']}/"
      f"{item['maximum_absolute_coefficient_excluding_offset']}/"
      f"{item['coefficient_bits']}/{item['quadratic_density']:.6f}"
    )
  rows.append(
    "# projected coordinate rows: bits primes clique/quadratic/coefbits "
    "ordinary_vars/conditional_compact_vars"
  )
  for row in payload["coordinate_projection"]:
    rows.append(
      f"projected bits={row['total_product_bits']} primes={row['primes']} "
      f"reconstruction={row['one_square_clique_size']}/"
      f"{row['reconstruction_quadratic_terms']}/"
      f"{row['reconstruction_coefficient_bits']} "
      f"variables={row['ordinary_total_variables']}/"
      f"{row['conditional_compact_total_variables']} "
      f"carry_occurrences={row['carry_input_bit_occurrences']}"
    )
  rows.append(
    "# binary carry-word coordinate rows: bits carry_vars ordinary_total/"
    "conditional_total coefficient_bits/coupler_upper_bound"
  )
  for row in payload["coordinate_projection"]:
    rows.append(
      f"carry-word bits={row['total_product_bits']} "
      f"carry_vars={row['binary_carry_variables']} "
      f"variables={row['ordinary_binary_carry_total_variables']}/"
      f"{row['conditional_compact_binary_carry_total_variables']} "
      f"coefficient_bits="
      f"{row['binary_carry_coefficient_bits_upper_bound']} "
      f"coupler_bound={row['binary_carry_quadratic_terms_upper_bound']}"
    )
  rows.append(
    "# rectangular carry projection at 4096 bits: width blocks/carry_vars/"
    "coefficient_bits/coupler_upper_bound"
  )
  for row in payload["rectangular_carry_projection"]:
    rows.append(
      f"carry-block bits={row['total_product_bits']} "
      f"width={row['block_width']} blocks={row['blocks_per_equality']} "
      f"carry_vars={row['carry_variables']} "
      f"coefficient_bits={row['coefficient_bits_upper_bound']} "
      f"coupler_bound={row['quadratic_terms_upper_bound']}"
    )
  rows.append(
    "# product-tree carry incidence: bits relations/weighted_uses/bit_occurrences "
    "ordinary_vars/conditional_compact_vars"
  )
  for row in payload["tree_carry_projection"]:
    rows.append(
      f"tree-carry bits={row['total_product_bits']} "
      f"incidence={row['relations']}/{row['weighted_variable_uses']}/"
      f"{row['carry_input_bit_occurrences']} "
      f"variables={row['ordinary_tree_variables']}/"
      f"{row['conditional_compact_tree_variables_before_carries']}"
    )
  rows.append(
    "# node-local NAF estimate: bits relations/binary_digits/naf_digits/"
    "word_additions/bit_adder_sites"
  )
  for row in payload["tree_signed_digit_projection"]:
    rows.append(
      f"tree-naf bits={row['total_product_bits']} "
      f"estimate={row['relations']}/{row['binary_constant_digits']}/"
      f"{row['naf_constant_digits']}/{row['naf_word_additions']}/"
      f"{row['naf_bit_adder_sites_upper_bound']}"
    )
  rows.append(
    "# flat coordinate signed digits: bits binary/NAF digits, maximum "
    "height, carry span, coefficient bits"
  )
  for row in payload["coordinate_signed_digit_projection"]:
    binary = row["binary"]
    naf = row["naf"]
    centered = row["centered_prefix"]
    rows.append(
      f"coordinate-naf bits={row['total_product_bits']} "
      f"digits={binary['digits']}/{naf['digits']}/{centered['digits']} "
      f"height={binary['maximum_total_column_height']}/"
      f"{naf['maximum_total_column_height']}/"
      f"{centered['maximum_total_column_height']} "
      f"carry_span={binary['maximum_carry_span']}/"
      f"{naf['maximum_carry_span']}/"
      f"{centered['maximum_carry_span']} "
      f"coefficient_bits={binary['coefficient_bits_upper_bound']}/"
      f"{naf['coefficient_bits_upper_bound']}/"
      f"{centered['coefficient_bits_upper_bound']}"
    )
  return "\n".join(rows) + "\n"


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("--json", type=Path, required=True)
  parser.add_argument("--text", type=Path, required=True)
  args = parser.parse_args()
  payload = {
    "format": "cryptoqubo.crt-reconstruction-profile.v1",
    "measured": [
      measured_case(bits, reduction)
      for bits in DEFAULT_MEASURED_BITS
      for reduction in ("coordinate", "tree")
    ],
    "coordinate_projection": [
      coordinate_projection(bits) for bits in DEFAULT_PLANNED_BITS
    ],
    "rectangular_carry_projection": [
      rectangular_carry_projection(4096, width) for width in (1, 2, 3)
    ],
    "tree_carry_projection": [
      tree_carry_projection(bits) for bits in DEFAULT_PLANNED_BITS
    ],
    "tree_signed_digit_projection": [
      tree_signed_digit_projection(bits) for bits in DEFAULT_PLANNED_BITS
    ],
    "coordinate_signed_digit_projection": [
      coordinate_signed_digit_projection(bits)
      for bits in DEFAULT_PLANNED_BITS
    ],
    "conclusion": (
      "constant-width rectangular carries reduce coordinate coefficient "
      "precision to O(log n) bits with O(n log n) variables; fixed-height "
      "slicing bounds local coefficients but is quadratic on the dense flat "
      "CRT bit-incidence representation"
    ),
  }
  _atomic_write(args.json, json.dumps(payload, indent=2) + "\n")
  _atomic_write(args.text, render_text(payload))
  print(render_text(payload), end="")


if __name__ == "__main__":
  main()
