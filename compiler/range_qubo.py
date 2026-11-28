"""Solver-free ideal QUBOs for ranges of unsigned binary integers.

An inclusive range is decomposed into its canonical disjoint dyadic blocks.
Each block is a Boolean prefix.  A one-hot selector would give an immediate
quadratic union construction; eliminating one selector leaves ``t - 1``
auxiliaries for ``t`` blocks.  A small pair penalty keeps the eliminated
selector nonnegative on assignments selecting multiple remaining blocks.

This construction performs no binary addition, comparison circuit, LP, MILP,
or SAT search.  It is a conservative baseline: the atom/SAT synthesizer often
compresses the same six-bit predicates much further.
"""

from __future__ import annotations

from itertools import combinations, permutations, product
from math import gcd

from compiler.atom_qubo import (
  AtomQuboEncoding,
  evaluate_qubo,
  qubo_coefficient_count,
)


__all__ = [
  "binary_range_dyadic_blocks",
  "binary_range_consecutive_product_qubo",
  "binary_range_direct_qubo",
  "binary_prefix_nested_qubo",
  "binary_prefix_sparse_qubo",
  "binary_range_nested_endpoint_qubo",
  "binary_range_sparse_endpoint_qubo",
  "binary_prefix_four_set_bit_trade_core",
]


def binary_range_dyadic_blocks(
  bits: int, lower: int, upper: int
) -> tuple[tuple[int, int], ...]:
  """Return ``(prefix, prefix_length)`` for the canonical dyadic cover."""

  if bits < 1:
    raise ValueError("bits must be positive")
  limit = 1 << bits
  if not 0 <= lower <= upper < limit:
    raise ValueError("range must satisfy 0 <= lower <= upper < 2**bits")
  blocks = []
  current = lower
  while current <= upper:
    remaining = upper - current + 1
    size = current & -current
    if size == 0:
      size = 1 << (remaining.bit_length() - 1)
    while size > remaining:
      size >>= 1
    suffix_bits = size.bit_length() - 1
    blocks.append((current >> suffix_bits, bits - suffix_bits))
    current += size
  return tuple(blocks)


def _pair_position(variable_count: int, first: int, second: int) -> int:
  if first > second:
    first, second = second, first
  if first == second:
    return 1 + first
  before = first * (2 * variable_count - first - 1) // 2
  return 1 + variable_count + before + second - first - 1


def _two_complete_weights(total: int) -> tuple[int, ...]:
  """Return the fewest weights whose subset sums have gaps at most two."""

  if total < 0:
    raise ValueError("two-complete total must be nonnegative")
  if total == 0:
    return ()
  width = (total + 1).bit_length() - 1
  weights = [1 << index for index in range(1, width)]
  weights.append(total - sum(weights))
  weights.sort()
  reachable = 0
  for weight in weights:
    if not 1 <= weight <= reachable + 2:
      raise AssertionError("two-complete weight construction has a gap")
    reachable += weight
  if reachable != total:
    raise AssertionError("two-complete weights have the wrong sum")
  return tuple(weights)


def _primitive_coefficients(coefficients: list[int]) -> tuple[int, ...]:
  divisor = 0
  for coefficient in coefficients:
    divisor = gcd(divisor, abs(coefficient))
  if divisor == 0:
    return tuple(coefficients)
  return tuple(coefficient // divisor for coefficient in coefficients)


def _add_linear_term(
  coefficients: list[int], variable: int, scale: int = 1
) -> None:
  coefficients[1 + variable] += scale


def _add_pair_term(
  coefficients: list[int], variable_count: int,
  first: int, second: int, scale: int = 1,
) -> None:
  if first == second:
    _add_linear_term(coefficients, first, scale)
    return
  coefficients[_pair_position(
    variable_count, first, second
  )] += scale


def _affine_product_coefficients(
  weights: tuple[int, ...], constant: int, *, square: bool = False
) -> tuple[int, ...]:
  """Expand ``L**2`` or ``L*(L-1)`` in atom-QUBO coefficient order."""

  variable_count = len(weights)
  coefficients = [0] * qubo_coefficient_count(variable_count)
  coefficients[0] = constant * constant
  if not square:
    coefficients[0] -= constant
  for index, weight in enumerate(weights):
    coefficients[1 + index] = weight * weight + 2 * constant * weight
    if not square:
      coefficients[1 + index] -= weight
  for first in range(variable_count):
    for second in range(first + 1, variable_count):
      coefficients[_pair_position(variable_count, first, second)] = (
        2 * weights[first] * weights[second]
      )
  return _primitive_coefficients(coefficients)


def binary_range_consecutive_product_qubo(
  bits: int, lower: int, upper: int
) -> AtomQuboEncoding:
  """Construct a minimum-label single consecutive-product range QUBO.

  Write the encoded unsigned integer as ``X`` and choose

  ``A(z) = lower + sum(weight_i * z_i)``.

  The weights are *two-complete*: their subset sums start at zero, end at
  ``upper-lower-1``, and have gaps at most two.  Thus every integer in the
  interval is either ``A`` or ``A+1`` for some auxiliary label, while no value
  outside the interval is.  Consequently

  ``Q = (X-A) * (X-A-1)``

  is an exact ideal QUBO.  It uses ``ceil(log2(length))-1`` auxiliaries, which
  is optimal within any single consecutive-product construction because each
  of ``2**m`` labels supplies at most two roots.  Singleton ranges use the
  square ``(X-lower)**2``; the universal range uses the zero QUBO.

  This construction minimizes auxiliary labels, not coefficient magnitude:
  binary place values make its largest coefficients grow exponentially in the
  input width.  :func:`binary_range_direct_qubo` is the small-coefficient
  alternative.
  """

  if bits < 1:
    raise ValueError("bits must be positive")
  limit = 1 << bits
  if not 0 <= lower <= upper < limit:
    raise ValueError("range must satisfy 0 <= lower <= upper < 2**bits")
  length = upper - lower + 1
  if length == limit:
    coefficients = (0,) * qubo_coefficient_count(bits)
    return AtomQuboEncoding(
      "sat", bits, 0, coefficients, (), (), 0, False, 0, 0,
      "solver-free universal range",
    )

  input_weights = tuple(1 << (bits - 1 - index) for index in range(bits))
  if length == 1:
    coefficients = _affine_product_coefficients(
      input_weights, -lower, square=True
    )
    return AtomQuboEncoding(
      "sat", bits, 0, coefficients, (), (), 0, False, 0, 0,
      "solver-free singleton square",
    )

  selector_weights = _two_complete_weights(length - 2)
  auxiliary_count = len(selector_weights)
  coefficients = _affine_product_coefficients(
    input_weights + tuple(-weight for weight in selector_weights),
    -lower,
  )
  columns = [[0] * limit for _ in range(auxiliary_count)]
  label_by_sum = {}
  for label in range(1 << auxiliary_count):
    selected = sum(
      weight
      for index, weight in enumerate(selector_weights)
      if (label >> (auxiliary_count - 1 - index)) & 1
    )
    label_by_sum.setdefault(selected, label)
  for value in range(lower, upper + 1):
    offset = value - lower
    witness = label_by_sum.get(offset)
    if witness is None:
      witness = label_by_sum.get(offset - 1)
    if witness is None:
      raise AssertionError("two-complete weights failed to cover the range")
    for index in range(auxiliary_count):
      columns[index][value] = (
        witness >> (auxiliary_count - 1 - index)
      ) & 1
  return AtomQuboEncoding(
    "sat",
    bits,
    auxiliary_count,
    coefficients,
    tuple(tuple(column) for column in columns),
    (),
    0,
    False,
    0,
    0,
    "solver-free minimum-label consecutive-product range construction",
  )


def binary_prefix_sparse_qubo(bits: int, cutoff: int) -> AtomQuboEncoding:
  """Construct a compact QUBO for ``0 <= X < cutoff`` from cutoff bits.

  This is an endpoint-structural construction, rather than a slack encoding.
  Let the set-bit positions of ``cutoff`` be ``r > s > ...`` (positions are
  counted from the least-significant input bit).  The comparison ``X >=
  cutoff`` is a nested positive-prefix polynomial.  Three cases collapse to
  especially small QUBOs:

  * one or two set bits require no auxiliaries;
  * three set bits require one conjunction auxiliary;
  * any number of set bits is supported when all but the leading set bit form
    one consecutive run.  The remaining high-degree term is a symmetric
    positive monomial and is encoded by the optimal consecutive-pair formula
    in its Hamming match count.

  For example, when ``cutoff = 2**r + 2**s`` the returned polynomial is

  ``sum(x_i for i > r) + x_r * sum(x_i for s <= i < r)``.

  The function raises :class:`ValueError` outside these proved sparse/run
  families.  It never invokes SAT, LP, MILP, or binary arithmetic circuitry.
  """

  if bits < 1:
    raise ValueError("bits must be positive")
  limit = 1 << bits
  if not 1 <= cutoff <= limit:
    raise ValueError("cutoff must satisfy 1 <= cutoff <= 2**bits")
  if cutoff == limit:
    return AtomQuboEncoding(
      "sat", bits, 0, (0,) * qubo_coefficient_count(bits), (), (), 0,
      False, 0, 0, "solver-free universal prefix range",
    )

  positions = tuple(
    position for position in range(bits - 1, -1, -1)
    if (cutoff >> position) & 1
  )
  selected_variables = tuple(bits - 1 - position for position in positions)
  set_bit_count = len(positions)
  bottom_run = (
    set_bit_count >= 2
    and all(
      positions[index] == positions[index + 1] + 1
      for index in range(1, set_bit_count - 1)
    )
  )
  if set_bit_count > 3 and not bottom_run:
    raise ValueError(
      "compact sparse-prefix formula requires at most three set bits or "
      "a consecutive run below the leading set bit"
    )

  # One and two set bits are already quadratic.
  if set_bit_count <= 2:
    coefficients = [0] * qubo_coefficient_count(bits)
    leading_variable = selected_variables[0]
    for variable in range(leading_variable):
      _add_linear_term(coefficients, variable)
    if set_bit_count == 1:
      _add_linear_term(coefficients, leading_variable)
    else:
      trailing_variable = selected_variables[1]
      for variable in range(leading_variable + 1, trailing_variable + 1):
        _add_pair_term(
          coefficients, bits, leading_variable, variable
        )
    return AtomQuboEncoding(
      "sat", bits, 0, _primitive_coefficients(coefficients), (), (), 0,
      False, 0, 0,
      "solver-free sparse binary-prefix comparison",
    )

  # With three arbitrary set bits, retain the conjunction of the two leading
  # selected bits.  Every summand is nonnegative, so an incorrect auxiliary
  # label cannot cancel a violated comparison branch.
  if set_bit_count == 3 and not bottom_run:
    variable_count = bits + 1
    auxiliary = bits
    coefficients = [0] * qubo_coefficient_count(variable_count)
    leading, middle, trailing = selected_variables
    for variable in range(leading):
      _add_linear_term(coefficients, variable)
    for variable in range(leading + 1, middle):
      _add_pair_term(
        coefficients, variable_count, leading, variable
      )
    for variable in range(middle + 1, trailing + 1):
      _add_pair_term(
        coefficients, variable_count, auxiliary, variable
      )
    # Rosenberg's nonnegative AND penalty for z = x_leading*x_middle.
    _add_pair_term(
      coefficients, variable_count, leading, middle
    )
    _add_pair_term(
      coefficients, variable_count, leading, auxiliary, -2
    )
    _add_pair_term(
      coefficients, variable_count, middle, auxiliary, -2
    )
    _add_linear_term(coefficients, auxiliary, 3)
    column = tuple(
      (
        ((value >> positions[0]) & 1)
        & ((value >> positions[1]) & 1)
      ) if value < cutoff else 0
      for value in range(limit)
    )
    return AtomQuboEncoding(
      "sat", bits, 1, _primitive_coefficients(coefficients), (column,), (),
      0, False, 0, 0,
      "solver-free three-set-bit binary-prefix comparison",
    )

  # The lower selected positions are consecutive, so the only nonquadratic
  # comparison branch is the product of all selected bits.  Encode that
  # positive monomial by pairing all legal match counts 0..t-1.  The
  # two-complete weights use the fewest labels for this consecutive-product
  # form and never cover the excluded all-one match count t.
  selector_weights = _two_complete_weights(set_bit_count - 2)
  auxiliary_count = len(selector_weights)
  variable_count = bits + auxiliary_count
  affine_weights = [0] * variable_count
  for variable in selected_variables:
    affine_weights[variable] = 1
  for index, weight in enumerate(selector_weights):
    affine_weights[bits + index] = -weight
  coefficients = list(_affine_product_coefficients(
    tuple(affine_weights), 0
  ))
  leading = selected_variables[0]
  second = selected_variables[1]
  for variable in range(leading):
    _add_linear_term(coefficients, variable)
  for variable in range(leading + 1, second):
    _add_pair_term(
      coefficients, variable_count, leading, variable
    )

  label_by_match_count: dict[int, int] = {}
  for label in range(1 << auxiliary_count):
    selected = sum(
      weight
      for index, weight in enumerate(selector_weights)
      if (label >> (auxiliary_count - 1 - index)) & 1
    )
    label_by_match_count.setdefault(selected, label)
    label_by_match_count.setdefault(selected + 1, label)
  columns = [[0] * limit for _ in range(auxiliary_count)]
  for value in range(cutoff):
    match_count = sum((value >> position) & 1 for position in positions)
    label = label_by_match_count.get(match_count)
    if label is None:
      raise AssertionError("two-complete monomial labels left a gap")
    for index in range(auxiliary_count):
      columns[index][value] = (
        label >> (auxiliary_count - 1 - index)
      ) & 1
  return AtomQuboEncoding(
    "sat", bits, auxiliary_count, _primitive_coefficients(coefficients),
    tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
    "solver-free sparse-run binary-prefix comparison",
  )


def _binary_tuple(value: int, width: int) -> tuple[int, ...]:
  return tuple((value >> (width - 1 - index)) & 1 for index in range(width))


def _zero_auxiliary_labels(
  encoding: AtomQuboEncoding, input_value: int,
) -> tuple[int, ...]:
  if encoding.coefficients is None:
    raise ValueError("encoding has no coefficients")
  original = _binary_tuple(input_value, encoding.input_count)
  return tuple(
    label
    for label in range(1 << encoding.auxiliary_count)
    if evaluate_qubo(
      encoding.coefficients,
      original + _binary_tuple(label, encoding.auxiliary_count),
    ) == 0
  )


def binary_prefix_nested_qubo(bits: int, cutoff: int) -> AtomQuboEncoding:
  """Construct ``0 <= X < cutoff`` by a nested prefix-conjunction chain.

  Sparse and consecutive-run cutoffs use :func:`binary_prefix_sparse_qubo`.
  For every other cutoff, let ``v_0, ..., v_(t-1)`` be its selected input-bit
  positions from most to least significant.  Auxiliary ``z_j`` stores the
  conjunction through ``v_(j+1)``.  Nonnegative Rosenberg penalties enforce
  that chain, while each comparison gap is multiplied by the preceding prefix
  conjunction.  The result is a direct low-coefficient formula using ``t-2``
  auxiliaries; no coefficient or truth-table search is performed.
  """

  try:
    return binary_prefix_sparse_qubo(bits, cutoff)
  except ValueError:
    pass
  limit = 1 << bits
  if not 1 <= cutoff < limit:
    raise ValueError("cutoff must satisfy 1 <= cutoff <= 2**bits")
  positions = tuple(
    position for position in range(bits - 1, -1, -1)
    if (cutoff >> position) & 1
  )
  selected_variables = tuple(bits - 1 - position for position in positions)
  auxiliary_count = len(selected_variables) - 2
  if auxiliary_count < 1:
    raise AssertionError("sparse prefix cases must have returned already")
  variable_count = bits + auxiliary_count
  coefficients = [0] * qubo_coefficient_count(variable_count)
  leading = selected_variables[0]
  for variable in range(leading):
    _add_linear_term(coefficients, variable)

  def prefix_variable(selected_index: int) -> int:
    if selected_index == 0:
      return selected_variables[0]
    return bits + selected_index - 1

  for selected_index in range(len(selected_variables) - 1):
    start = selected_variables[selected_index] + 1
    stop = selected_variables[selected_index + 1]
    if selected_index == len(selected_variables) - 2:
      stop += 1
    multiplier = prefix_variable(selected_index)
    for variable in range(start, stop):
      _add_pair_term(
        coefficients, variable_count, multiplier, variable
      )

  # z_j = prefix_j * x_(j+1), where prefix_0 is the leading input bit and
  # every later prefix is the preceding auxiliary.
  for auxiliary_index in range(auxiliary_count):
    output = bits + auxiliary_index
    first = (
      selected_variables[0]
      if auxiliary_index == 0
      else bits + auxiliary_index - 1
    )
    second = selected_variables[auxiliary_index + 1]
    _add_pair_term(coefficients, variable_count, first, second)
    _add_pair_term(
      coefficients, variable_count, first, output, -2
    )
    _add_pair_term(
      coefficients, variable_count, second, output, -2
    )
    _add_linear_term(coefficients, output, 3)

  columns = [[0] * limit for _ in range(auxiliary_count)]
  for value in range(cutoff):
    prefix = (value >> positions[0]) & 1
    for auxiliary_index in range(auxiliary_count):
      prefix &= (value >> positions[auxiliary_index + 1]) & 1
      columns[auxiliary_index][value] = prefix
  return AtomQuboEncoding(
    "sat", bits, auxiliary_count, _primitive_coefficients(coefficients),
    tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
    "solver-free nested binary-prefix comparison",
  )


def binary_prefix_four_set_bit_trade_core(
  bits: int, cutoff: int,
) -> tuple[tuple[tuple[int, ...], tuple[int, ...]], ...]:
  """Return a symbolic one-auxiliary impossibility core for a cutoff.

  ``cutoff`` must have four set bits whose three least-significant positions
  are not consecutive.  The result contains either three or seven exact
  four-versus-four quadratic moment trades.  In every pair, the first side is
  below the cutoff and the second side contains a rejected row.  Every first-
  side row occurs an even number of times across an odd number of trades.

  A one-bit auxiliary coloring would require XOR one on each first side.
  XORing the complete core therefore gives ``0 = 1`` and proves that one
  auxiliary is impossible.  The construction uses only bit masks and applies
  at every input width.
  """

  if bits < 4:
    raise ValueError("four-set-bit cores require at least four input bits")
  limit = 1 << bits
  if not 1 <= cutoff < limit or cutoff.bit_count() != 4:
    raise ValueError("cutoff must be a non-universal four-set-bit value")
  positions = tuple(
    position for position in range(bits - 1, -1, -1)
    if (cutoff >> position) & 1
  )
  r, s, t, u = positions
  if s == t + 1 and t == u + 1:
    raise ValueError(
      "the three least-significant set positions are consecutive; "
      "a one-auxiliary formula exists"
    )
  R, S, T, U = (1 << position for position in positions)
  if t > u + 1:
    # A gap between the two lowest selected positions gives a seven-equation
    # odd dependency.  Any one gap coordinate works; choose u+1.
    G = 1 << (u + 1)
    trades = (
      (
        (0, T + U, R + S + U, R + S + T),
        (U, T, R + S, R + S + T + U),
      ),
      (
        (0, S + T, R + T + G, R + S + G),
        (T, S, R + G, R + S + T + G),
      ),
      (
        (0, S + T, R + T + G + U, R + S + G + U),
        (T, S, R + G + U, R + S + T + G + U),
      ),
      (
        (0, S + T + U, R + T, R + S + U),
        (T, S + U, R, R + S + T + U),
      ),
      (
        (0, S + T + U, R + T + G, R + S + G + U),
        (T, S + U, R + G, R + S + T + G + U),
      ),
      (
        (0, S + T + G, R + T, R + S + G),
        (T, S + G, R, R + S + T + G),
      ),
      (
        (T + U, S + T + G, R + T + G + U, R + S + T),
        (T + G + U, S + T, R + T + U, R + S + T + G),
      ),
    )
  else:
    # The two lowest positions are consecutive, so nonconsecutivity places a
    # gap immediately above them.  Three trades already form an odd cycle.
    G = 1 << (t + 1)
    trades = (
      (
        (0, T + U, R + S + U, R + S + T),
        (U, T, R + S, R + S + T + U),
      ),
      (
        (0, S + G, R + G + U, R + S + U),
        (G, S, R + U, R + S + G + U),
      ),
      (
        (T + U, S + G, R + G + U, R + S + T),
        (G + U, S + T, R + T + U, R + S + G),
      ),
    )
  normalized = tuple(
    (tuple(sorted(true_side)), tuple(sorted(invalid_side)))
    for true_side, invalid_side in trades
  )
  if not all(
    all(row < cutoff for row in true_side)
    and any(row >= cutoff for row in invalid_side)
    for true_side, invalid_side in normalized
  ):
    raise AssertionError("symbolic cutoff trade has invalid semantics")
  multiplicities: dict[int, int] = {}
  for true_side, _ in normalized:
    for row in true_side:
      multiplicities[row] = multiplicities.get(row, 0) + 1
  if len(normalized) % 2 != 1 or any(
    multiplicity % 2 for multiplicity in multiplicities.values()
  ):
    raise AssertionError("cutoff trade core is not an odd dependency")
  return normalized


def _binary_range_endpoint_qubo(
  bits: int,
  lower: int,
  upper: int,
  prefix_builder,
  description: str,
) -> AtomQuboEncoding:
  """Compose two direct endpoint comparisons, sharing compatible labels.

  The lower comparison is obtained by complementing the input bits:

  ``X >= lower  <=>  bit_complement(X) < 2**bits - lower``.

  Auxiliary coordinates are identified as aggressively as possible.
  Coordinate permutations and complements are tried directly; an
  identification is retained only when every value in the interval has a
  common zero label.  This Boolean compatibility calculation never searches
  QUBO coefficients.  The final coefficients follow by exact quadratic
  interpolation of the composed closed-form energies.
  """

  if bits < 1:
    raise ValueError("bits must be positive")
  limit = 1 << bits
  if not 0 <= lower <= upper < limit:
    raise ValueError("range must satisfy 0 <= lower <= upper < 2**bits")
  lower_encoding = prefix_builder(bits, limit - lower)
  upper_encoding = prefix_builder(bits, upper + 1)
  lower_width = lower_encoding.auxiliary_count
  upper_width = upper_encoding.auxiliary_count

  lower_zero_labels = {
    value: _zero_auxiliary_labels(
      lower_encoding, limit - 1 - value
    )
    for value in range(lower, upper + 1)
  }
  upper_zero_labels = {
    value: _zero_auxiliary_labels(upper_encoding, value)
    for value in range(lower, upper + 1)
  }

  def label_bit(label: int, width: int, index: int) -> int:
    return (label >> (width - 1 - index)) & 1

  def compatible(
    pairs: tuple[tuple[int, int, int], ...],
  ) -> bool:
    return all(
      any(
        all(
          label_bit(lower_label, lower_width, lower_index)
          == (
            label_bit(upper_label, upper_width, upper_index) ^ flipped
          )
          for lower_index, upper_index, flipped in pairs
        )
        for lower_label in lower_zero_labels[value]
        for upper_label in upper_zero_labels[value]
      )
      for value in range(lower, upper + 1)
    )

  compatible_pairings: list[tuple[tuple[int, int, int], ...]] = []
  for shared in range(min(lower_width, upper_width), -1, -1):
    for lower_indices in combinations(range(lower_width), shared):
      for upper_indices in permutations(range(upper_width), shared):
        for flips in product((0, 1), repeat=shared):
          pairs = tuple(zip(lower_indices, upper_indices, flips))
          if compatible(pairs):
            compatible_pairings.append(pairs)
    if compatible_pairings:
      break
  if not compatible_pairings:
    raise AssertionError("independent endpoint auxiliaries must be compatible")

  def compose(
    pairs: tuple[tuple[int, int, int], ...],
  ) -> AtomQuboEncoding:
    paired_lower = {lower_index for lower_index, _, _ in pairs}
    lower_map: dict[int, tuple[int, int]] = {
      lower_index: (upper_index, flipped)
      for lower_index, upper_index, flipped in pairs
    }
    next_global = upper_width
    for lower_index in range(lower_width):
      if lower_index in paired_lower:
        continue
      lower_map[lower_index] = (next_global, 0)
      next_global += 1
    auxiliary_count = next_global
    variable_count = bits + auxiliary_count

    def composed_energy(row: tuple[int, ...]) -> int:
      original = row[:bits]
      auxiliary = row[bits:]
      upper_auxiliary = tuple(auxiliary[index] for index in range(upper_width))
      lower_auxiliary = tuple(
        auxiliary[lower_map[index][0]] ^ lower_map[index][1]
        for index in range(lower_width)
      )
      return evaluate_qubo(
        upper_encoding.coefficients,
        original + upper_auxiliary,
      ) + evaluate_qubo(
        lower_encoding.coefficients,
        tuple(1 - bit for bit in original) + lower_auxiliary,
      )

    origin = (0,) * variable_count
    constant = composed_energy(origin)
    linear = []
    for variable in range(variable_count):
      row = list(origin)
      row[variable] = 1
      linear.append(composed_energy(tuple(row)) - constant)
    coefficients = [constant, *linear]
    for first in range(variable_count):
      for second in range(first + 1, variable_count):
        row = list(origin)
        row[first] = row[second] = 1
        coefficients.append(
          composed_energy(tuple(row))
          - constant - linear[first] - linear[second]
        )

    columns = [[0] * limit for _ in range(auxiliary_count)]
    for value in range(lower, upper + 1):
      witness = None
      for lower_label in lower_zero_labels[value]:
        for upper_label in upper_zero_labels[value]:
          if not all(
            label_bit(lower_label, lower_width, lower_index)
            == (
              label_bit(upper_label, upper_width, upper_index) ^ flipped
            )
            for lower_index, upper_index, flipped in pairs
          ):
            continue
          global_bits = list(_binary_tuple(upper_label, upper_width))
          global_bits.extend([0] * (auxiliary_count - upper_width))
          for lower_index in range(lower_width):
            global_index, flipped = lower_map[lower_index]
            if lower_index in paired_lower:
              continue
            global_bits[global_index] = (
              label_bit(lower_label, lower_width, lower_index) ^ flipped
            )
          witness = global_bits
          break
        if witness is not None:
          break
      if witness is None:
        raise AssertionError("compatible endpoint labels disappeared")
      for index, bit in enumerate(witness):
        columns[index][value] = bit
    return AtomQuboEncoding(
      "sat", bits, auxiliary_count, _primitive_coefficients(coefficients),
      tuple(tuple(column) for column in columns), (), 0, False, 0, 0,
      f"solver-free {description} endpoint composition; "
      f"shared {len(pairs)} labels",
    )

  candidates = tuple(compose(pairs) for pairs in compatible_pairings)
  return min(
    candidates,
    key=lambda encoding: (
      encoding.auxiliary_count,
      max(map(abs, encoding.coefficients or (0,))),
      sum(map(abs, encoding.coefficients or ())),
    ),
  )


def binary_range_sparse_endpoint_qubo(
  bits: int, lower: int, upper: int,
) -> AtomQuboEncoding:
  """Compose sparse/run endpoint formulas and share compatible auxiliaries.

  A :class:`ValueError` means that at least one endpoint is outside the
  currently proved sparse/run cutoff family, not that the range is
  unencodable.
  """

  return _binary_range_endpoint_qubo(
    bits, lower, upper, binary_prefix_sparse_qubo, "sparse",
  )


def binary_range_nested_endpoint_qubo(
  bits: int, lower: int, upper: int,
) -> AtomQuboEncoding:
  """Construct any binary interval from nested endpoint comparisons.

  This is the fully general comparator-style formula.  It applies sparse/run
  compression at each endpoint, falls back to prefix conjunction chains, and
  shares compatible endpoint auxiliaries.  It is solver-free and has small
  integer coefficients, but is not claimed globally auxiliary-minimal.
  """

  return _binary_range_endpoint_qubo(
    bits, lower, upper, binary_prefix_nested_qubo, "nested",
  )


def _add_mismatch(
  coefficients: list[int],
  *,
  variable_count: int,
  prefix: int,
  prefix_length: int,
  multiplier_variable: int | None = None,
  scale: int = 1,
) -> None:
  """Add ``scale * z * M_prefix(x)`` (or just ``scale * M``)."""

  if qubo_coefficient_count(variable_count) != len(coefficients):
    raise AssertionError("invalid QUBO coefficient length")
  for position in range(prefix_length):
    required = (prefix >> (prefix_length - 1 - position)) & 1
    if multiplier_variable is None:
      if required:
        coefficients[0] += scale
        coefficients[1 + position] -= scale
      else:
        coefficients[1 + position] += scale
      continue
    if required:
      coefficients[1 + multiplier_variable] += scale
      coefficients[_pair_position(
        variable_count, position, multiplier_variable
      )] -= scale
    else:
      coefficients[_pair_position(
        variable_count, position, multiplier_variable
      )] += scale


def binary_range_direct_qubo(
  bits: int, lower: int, upper: int
) -> AtomQuboEncoding:
  """Construct an exact range QUBO with ``dyadic_blocks - 1`` auxiliaries.

  If the blocks have mismatch counts ``M_0, ..., M_(t-1)``, the returned
  polynomial is

  ``M_0 + sum(z_j * (M_j - M_0)) + d_0 * sum(z_j*z_k)``,

  where block zero is chosen to have the shortest prefix and ``d_0`` is that
  prefix length.  Zero or one selected auxiliary reduces this to exactly one
  block mismatch.  With at least two selected auxiliaries, the pair penalty
  dominates the only negative term; disjoint prefixes make the inequality
  strict.  Hence the QUBO is nonnegative and is zero exactly on the range.
  """

  canonical_blocks = list(binary_range_dyadic_blocks(bits, lower, upper))
  candidates = []
  for default in range(len(canonical_blocks)):
    blocks = list(canonical_blocks)
    blocks[0], blocks[default] = blocks[default], blocks[0]
    auxiliary_count = len(blocks) - 1
    variable_count = bits + auxiliary_count
    coefficients = [0] * qubo_coefficient_count(variable_count)
    default_prefix, default_length = blocks[0]
    _add_mismatch(
      coefficients,
      variable_count=variable_count,
      prefix=default_prefix,
      prefix_length=default_length,
    )
    for index, (prefix, prefix_length) in enumerate(blocks[1:]):
      auxiliary = bits + index
      _add_mismatch(
        coefficients,
        variable_count=variable_count,
        prefix=prefix,
        prefix_length=prefix_length,
        multiplier_variable=auxiliary,
      )
      _add_mismatch(
        coefficients,
        variable_count=variable_count,
        prefix=default_prefix,
        prefix_length=default_length,
        multiplier_variable=auxiliary,
        scale=-1,
      )
    for first in range(auxiliary_count):
      for second in range(first + 1, auxiliary_count):
        coefficients[_pair_position(
          variable_count, bits + first, bits + second
        )] += default_length
    candidates.append((
      max(map(abs, coefficients), default=0),
      sum(map(abs, coefficients)),
      default,
      blocks,
      coefficients,
    ))

  _, _, default, blocks, coefficients = min(
    candidates, key=lambda candidate: candidate[:3]
  )
  auxiliary_count = len(blocks) - 1
  columns = [[0] * (1 << bits) for _ in range(auxiliary_count)]
  for block_index, (prefix, prefix_length) in enumerate(blocks[1:]):
    suffix_bits = bits - prefix_length
    start = prefix << suffix_bits
    for value in range(start, start + (1 << suffix_bits)):
      columns[block_index][value] = 1
  return AtomQuboEncoding(
    "sat",
    bits,
    auxiliary_count,
    tuple(coefficients),
    tuple(tuple(column) for column in columns),
    (),
    0,
    False,
    0,
    0,
    f"solver-free dyadic-block range construction; default block {default}",
  )
