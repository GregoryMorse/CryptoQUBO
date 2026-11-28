from itertools import product

from compiler.arithmetic_relation_tiles import (
  bounded_seven_term_product_counter_tile,
  clipped_deficit_counter5_tile,
  coefficient_four_seven_product_counter_tile,
  coefficient_four_seven_term_product_counter_tile,
  coefficient_four_signed_seven_term_product_counter_tile,
  coefficient_six_signed_seven_product_counter_tile,
  global_unsigned_multiplication_tile,
  global_unsigned_square_tile,
  modular_addition_tile,
  modular_constant_multiplication_tile,
  multi_product_counter_tile,
  modular_population_counter_tile,
  modular_subtraction_tile,
  modular_variable_multiplication_tile,
  nonnegative_product_selector_tile,
  population_counter_tile,
  product_population_counter_tile,
  unit_product_balance_tile,
  weighted_column_compressor_tile,
  windowed_unsigned_multiplication_tile,
  windowed_unsigned_square_tile,
)


def _assert_exact(tile):
  for assignment in product((0, 1), repeat=len(tile.qubo.variables)):
    energy = tile.energy(assignment)
    assert energy >= 0
    assert (energy == 0) == tile.is_valid(assignment)


def _assert_ideal(tile):
  semantic_count = tile.qubo.semantic_variables
  auxiliary_count = tile.qubo.auxiliary_variables
  for semantic in product((0, 1), repeat=semantic_count):
    energies = []
    for auxiliary in product((0, 1), repeat=auxiliary_count):
      assignment = semantic + auxiliary
      energy = tile.energy(assignment)
      assert energy >= 0
      energies.append(energy)
    assert (min(energies) == 0) == tile.is_valid(
      semantic + (0,) * auxiliary_count
    )


def test_population_counters_are_single_zero_auxiliary_atoms():
  for fanin in range(1, 9):
    tile = population_counter_tile(fanin)
    assert tile.local_auxiliaries == 0
    assert len(tile.output_names) == fanin.bit_length()
    _assert_exact(tile)


def test_full_adder_is_the_three_to_two_population_counter():
  tile = population_counter_tile(3)
  assert tile.equations == (
    "x0 + x1 + x2 = 1*s0 + 2*s1",
  )
  assert tile.maximum_absolute_coefficient == 4
  assert tile.quadratic_terms == 10


def test_clipped_deficit_counter_is_exact_and_zero_hidden_state():
  tile = clipped_deficit_counter5_tile()
  assert tile.local_auxiliaries == 0
  assert tile.output_names == ("u", "v")
  assert tile.maximum_absolute_coefficient == 20
  _assert_exact(tile)


def test_weighted_multi_column_compressor_is_exact():
  tile = weighted_column_compressor_tile((2, 1))
  assert tile.output_names == ("s0", "s1", "s2")
  assert tile.local_auxiliaries == 0
  _assert_exact(tile)


def test_modular_counter_has_canonical_residue_and_no_local_auxiliaries():
  tile = modular_population_counter_tile(5, 3)
  assert tile.local_auxiliaries == 0
  _assert_exact(tile)
  for inputs in product((0, 1), repeat=5):
    count = sum(inputs)
    assignment = {
      **{f"x{index}": value for index, value in enumerate(inputs)},
      **{f"r{residue}": int(residue == count % 3) for residue in range(3)},
      "q0": count // 3,
    }
    assert tile.energy(assignment) == 0


def test_ntt_modular_linear_atoms_are_exact_without_local_auxiliaries():
  for tile in (
    modular_constant_multiplication_tile(3, 2),
    modular_addition_tile(3),
    modular_subtraction_tile(3),
  ):
    assert tile.local_auxiliaries == 0
    _assert_exact(tile)


def test_ntt_modular_linear_atoms_project_to_the_intended_arithmetic():
  weights = (1, 1)  # bounded redundant representation of residues modulo 3
  constant = modular_constant_multiplication_tile(3, 2)
  addition = modular_addition_tile(3)
  subtraction = modular_subtraction_tile(3)
  for x_bits, y_bits, z_bits in product(
    product((0, 1), repeat=2), repeat=3
  ):
    x = sum(w * bit for w, bit in zip(weights, x_bits))
    y = sum(w * bit for w, bit in zip(weights, y_bits))
    z = sum(w * bit for w, bit in zip(weights, z_bits))
    assert any(
      constant.is_valid(x_bits + z_bits + (quotient,))
      for quotient in (0, 1)
    ) == (z == 2 * x % 3)
    assert any(
      addition.is_valid(x_bits + y_bits + z_bits + (quotient,))
      for quotient in (0, 1)
    ) == (z == (x + y) % 3)
    assert any(
      subtraction.is_valid(x_bits + y_bits + z_bits + (borrow,))
      for borrow in (0, 1)
    ) == (z == (x - y) % 3)


def test_ntt_pointwise_modular_product_is_ideal():
  tile = modular_variable_multiplication_tile(3)
  assert tile.local_auxiliaries == 3
  _assert_ideal(tile)

  weights = (1, 1)
  for x_bits, y_bits, z_bits in product(
    product((0, 1), repeat=2), repeat=3
  ):
    x = sum(w * bit for w, bit in zip(weights, x_bits))
    y = sum(w * bit for w, bit in zip(weights, y_bits))
    z = sum(w * bit for w, bit in zip(weights, z_bits))
    has_zero = any(
      tile.energy({
        "x0": x_bits[0], "x1": x_bits[1],
        "y0": y_bits[0], "y1": y_bits[1],
        "z0": z_bits[0], "z1": z_bits[1],
        "q0": quotient,
        **{
          f"__partial_product_{index}": value
          for index, value in enumerate(auxiliaries)
        },
      }) == 0
      for quotient in (0, 1)
      for auxiliaries in product((0, 1), repeat=3)
    )
    assert has_zero == (z == x * y % 3)


def test_unit_product_selector_absorbs_one_and_for_free():
  tile = unit_product_balance_tile({
    "z0": 1,
    "y0": -1,
    "y1": -2,
  })
  assert tile.local_auxiliaries == 0
  _assert_exact(tile)


def test_nonnegative_product_selector_absorbs_a_common_factor_bank():
  tile = nonnegative_product_selector_tile(
    {"r0": 1, "r1": 2},
    {"s0": 1, "s1": 2},
    output_names=("r0", "r1"),
  )
  assert tile.local_auxiliaries == 0
  assert tile.equations == ("R = c*(R+S), R>=0, S>=0",)
  _assert_exact(tile)


def test_nonnegative_product_selector_handles_constants_and_shared_bits():
  tile = nonnegative_product_selector_tile(
    {"shared": 2, "r": 1},
    {"shared": 1, "s": 3},
    selected_constant=1,
    rejected_constant=2,
  )
  assert tile.local_auxiliaries == 0
  _assert_exact(tile)


def test_nonnegative_product_selector_rejects_an_unproved_sign_promise():
  try:
    nonnegative_product_selector_tile({"r": -1}, {"s": 1})
  except ValueError as error:
    assert "nonnegative" in str(error)
  else:
    raise AssertionError("negative residual weights must be rejected")


def test_product_and_population_counter_fuse_without_local_auxiliaries():
  for addends in range(6):
    tile = product_population_counter_tile(addends)
    assert tile.local_auxiliaries == 0
    assert len(tile.output_names) == (addends + 1).bit_length()
    _assert_exact(tile)


def test_seven_term_product_counter_uses_improved_integer_selector():
  tile = product_population_counter_tile(6)
  assert tile.local_auxiliaries == 0
  assert len(tile.qubo.variables) == 11
  assert tile.maximum_absolute_coefficient == 36
  assert tile.quadratic_terms == 55
  _assert_exact(tile)


def test_seven_product_counter_has_six_witnesses_and_coefficient_36():
  tile = multi_product_counter_tile(7)
  assert tile.local_auxiliaries == 6
  assert len(tile.qubo.variables) == 23
  assert tile.maximum_absolute_coefficient == 36
  assert tile.quadratic_terms == 73


def test_multi_product_counter_uses_one_fewer_witness_than_products():
  for products, addends in ((2, 0), (2, 2), (3, 1)):
    tile = multi_product_counter_tile(products, addends)
    assert tile.local_auxiliaries == products - 1
    _assert_ideal(tile)


def test_coefficient_four_seven_term_counter_is_an_exact_ideal_lift():
  tile = coefficient_four_seven_term_product_counter_tile()
  assert tile.qubo.semantic_variables == 11
  assert tile.local_auxiliaries == 4
  assert len(tile.qubo.variables) == 15
  assert tile.maximum_absolute_coefficient == 4
  assert tile.quadratic_terms == 68
  assert sum(value != 0 for value in (
    (tile.qubo.offset,) + tile.qubo.linear
    + tuple(coefficient for _, _, coefficient in tile.qubo.quadratic)
  )) == 79
  _assert_ideal(tile)


def test_coefficient_six_seven_product_counter_has_canonical_witnesses():
  tile = coefficient_four_seven_product_counter_tile()
  assert tile.qubo.semantic_variables == 17
  assert tile.local_auxiliaries == 10
  assert len(tile.qubo.variables) == 27
  assert tile.maximum_absolute_coefficient == 6
  assert tile.quadratic_terms == 86
  assert sum(value != 0 for value in (
    (tile.qubo.offset,) + tile.qubo.linear
    + tuple(coefficient for _, _, coefficient in tile.qubo.quadratic)
  )) == 97

  for factor_bits in product((0, 1), repeat=14):
    products = tuple(
      factor_bits[2 * index] * factor_bits[2 * index + 1]
      for index in range(7)
    )
    total = sum(products)
    semantic = factor_bits + tuple((total >> bit) & 1 for bit in range(3))
    auxiliaries = products[:6] + (
      products[6],
      1 - products[6],
      (total >> 1) & 1,
      (total >> 2) & 1,
    )
    assert tile.energy(semantic + auxiliaries) == 0
    assert tile.is_valid(semantic + auxiliaries)


def test_product_heavy_seven_term_pareto_family():
  for product_count in range(1, 8):
    tile = bounded_seven_term_product_counter_tile(product_count)
    assert tile.local_auxiliaries == product_count + 3
    assert len(tile.qubo.variables) == 2 * product_count + 13
    assert tile.maximum_absolute_coefficient == (4 if product_count == 1 else 6)
    assert tile.quadratic_terms == 3 * product_count + 65
    assert sum(value != 0 for value in (
      (tile.qubo.offset,) + tile.qubo.linear
      + tuple(coefficient for _, _, coefficient in tile.qubo.quadratic)
    )) == 3 * product_count + 76


def test_signed_seven_term_counter_is_an_exact_max_four_ideal_lift():
  tile = coefficient_four_signed_seven_term_product_counter_tile()
  assert tile.qubo.semantic_variables == 11
  assert tile.local_auxiliaries == 4
  assert tile.maximum_absolute_coefficient == 4
  assert tile.quadratic_terms == 68
  assert sum(value != 0 for value in (
    (tile.qubo.offset,) + tile.qubo.linear
    + tuple(coefficient for _, _, coefficient in tile.qubo.quadratic)
  )) == 80
  _assert_ideal(tile)


def test_signed_seven_product_counter_has_max_six_canonical_witnesses():
  tile = coefficient_six_signed_seven_product_counter_tile()
  assert tile.qubo.semantic_variables == 17
  assert tile.local_auxiliaries == 10
  assert len(tile.qubo.variables) == 27
  assert tile.maximum_absolute_coefficient == 6
  assert tile.quadratic_terms == 86
  assert sum(value != 0 for value in (
    (tile.qubo.offset,) + tile.qubo.linear
    + tuple(coefficient for _, _, coefficient in tile.qubo.quadratic)
  )) == 98

  for factor_bits in product((0, 1), repeat=14):
    products = tuple(
      factor_bits[2 * index] * factor_bits[2 * index + 1]
      for index in range(7)
    )
    total = 1 - products[0] + sum(products[1:])
    semantic = factor_bits + tuple((total >> bit) & 1 for bit in range(3))
    auxiliaries = products[:6] + (
      products[6],
      1 - products[6],
      (total >> 1) & 1,
      (total >> 2) & 1,
    )
    assert tile.energy(semantic + auxiliaries) == 0
    assert tile.is_valid(semantic + auxiliaries)


def _multiplier_zero_witness(tile, first_bits, second_bits, left, right):
  assignment = {
    **{
      f"a{bit}": (left >> bit) & 1 for bit in range(first_bits)
    },
    **{
      f"b{bit}": (right >> bit) & 1 for bit in range(second_bits)
    },
    **{
      f"y{bit}": ((left * right) >> bit) & 1
      for bit in range(first_bits + second_bits)
    },
  }
  residual_products = [
    (i, j)
    for i in range(first_bits)
    for j in range(second_bits)
    if i + j >= 1 and (i, j) != (0, 1)
  ]
  assignment.update({
    f"__product_{index}": (
      ((left >> i) & 1) & ((right >> j) & 1)
    )
    for index, (i, j) in enumerate(residual_products)
  })
  return assignment


def test_global_multiplier_saves_two_schoolbook_products_solver_free():
  for first_bits, second_bits in ((2, 2), (3, 3), (4, 4)):
    tile = global_unsigned_multiplication_tile(first_bits, second_bits)
    assert tile.local_auxiliaries == first_bits * second_bits - 2
    for left in range(1 << first_bits):
      for right in range(1 << second_bits):
        assignment = _multiplier_zero_witness(
          tile, first_bits, second_bits, left, right
        )
        assert tile.is_valid(assignment)
        assert tile.energy(assignment) == 0


def _square_zero_witness(tile, width, value):
  assignment = {
    **{f"x{bit}": (value >> bit) & 1 for bit in range(width)},
    **{
      f"y{bit}": ((value * value) >> bit) & 1
      for bit in range(2 * width)
    },
  }
  residual_products = [
    (first, second)
    for first in range(width)
    for second in range(first + 1, width)
    if (first, second) != (0, 1)
  ]
  assignment.update({
    f"__product_{index}": (
      ((value >> first) & 1) & ((value >> second) & 1)
    )
    for index, (first, second) in enumerate(residual_products)
  })
  return assignment


def test_global_six_bit_square_has_fourteen_constructive_auxiliaries():
  tile = global_unsigned_square_tile(6)
  assert tile.local_auxiliaries == 14
  for value in range(64):
    assignment = _square_zero_witness(tile, 6, value)
    assert tile.is_valid(assignment)
    assert tile.energy(assignment) == 0


def _windowed_multiplier_zero_witness(
  tile, first_bits, second_bits, boundaries, left, right
):
  assignment = {
    **{
      f"a{bit}": (left >> bit) & 1 for bit in range(first_bits)
    },
    **{
      f"b{bit}": (right >> bit) & 1 for bit in range(second_bits)
    },
    **{
      f"y{bit}": ((left * right) >> bit) & 1
      for bit in range(first_bits + second_bits)
    },
  }
  carry = 0
  boundary_set = set(boundaries)
  for column in range(first_bits + second_bits):
    carry += sum(
      ((left >> first) & 1) & ((right >> second) & 1)
      for first in range(first_bits)
      for second in range(second_bits)
      if first + second == column
    )
    carry >>= 1
    if column + 1 in boundary_set:
      bit = 0
      remaining = carry
      while remaining:
        assignment[f"carry{column + 1}_{bit}"] = remaining & 1
        remaining >>= 1
        bit += 1
      while f"carry{column + 1}_{bit}" in tile.qubo.variables:
        assignment[f"carry{column + 1}_{bit}"] = 0
        bit += 1

  starts = (1,) + tuple(boundaries)
  stops = tuple(boundaries) + (first_bits + second_bits,)
  for start, stop in zip(starts, stops):
    products = [
      (first, second)
      for first in range(first_bits)
      for second in range(second_bits)
      if start <= first + second < stop
    ]
    absorbed = next(
      index
      for index, (first, second) in enumerate(products)
      if first + second == start
    )
    witnessed = [
      pair for index, pair in enumerate(products) if index != absorbed
    ]
    assignment.update({
      f"__mul_w{start}_{stop}_p_{index}": (
        ((left >> first) & 1) & ((right >> second) & 1)
      )
      for index, (first, second) in enumerate(witnessed)
    })
  return assignment


def test_windowed_multiplier_is_ideal_at_two_bits():
  tile = windowed_unsigned_multiplication_tile(2, 2, (2,))
  assert tile.local_auxiliaries == 2
  _assert_ideal(tile)


def test_windowed_four_by_four_multiplier_saves_a_schoolbook_variable():
  boundaries = (2,)
  tile = windowed_unsigned_multiplication_tile(4, 4, boundaries)
  assert tile.local_auxiliaries == 14
  assert tile.maximum_absolute_coefficient == 2080
  for left in range(16):
    for right in range(16):
      assignment = _windowed_multiplier_zero_witness(
        tile, 4, 4, boundaries, left, right
      )
      assert tile.is_valid(assignment)
      assert tile.energy(assignment) == 0


def _windowed_square_zero_witness(tile, width, boundaries, value):
  assignment = {
    **{f"x{bit}": (value >> bit) & 1 for bit in range(width)},
    **{
      f"y{bit}": ((value * value) >> bit) & 1
      for bit in range(2 * width)
    },
  }
  carry = 0
  boundary_set = set(boundaries)
  for column in range(2 * width):
    carry += int(
      column % 2 == 0
      and column // 2 < width
      and (value >> (column // 2)) & 1
    )
    carry += sum(
      ((value >> first) & 1) & ((value >> second) & 1)
      for first in range(width)
      for second in range(first + 1, width)
      if first + second + 1 == column
    )
    carry >>= 1
    if column + 1 in boundary_set:
      bit = 0
      remaining = carry
      while remaining:
        assignment[f"carry{column + 1}_{bit}"] = remaining & 1
        remaining >>= 1
        bit += 1
      while f"carry{column + 1}_{bit}" in tile.qubo.variables:
        assignment[f"carry{column + 1}_{bit}"] = 0
        bit += 1

  starts = (2,) + tuple(boundaries)
  stops = tuple(boundaries) + (2 * width,)
  for start, stop in zip(starts, stops):
    products = [
      (first, second)
      for first in range(width)
      for second in range(first + 1, width)
      if start <= first + second + 1 < stop
    ]
    absorbed = next(
      index
      for index, (first, second) in enumerate(products)
      if first + second + 1 == start
    )
    witnessed = [
      pair for index, pair in enumerate(products) if index != absorbed
    ]
    assignment.update({
      f"__square_w{start}_{stop}_p_{index}": (
        ((value >> first) & 1) & ((value >> second) & 1)
      )
      for index, (first, second) in enumerate(witnessed)
    })
  return assignment


def test_windowed_three_bit_square_is_ideal():
  tile = windowed_unsigned_square_tile(3, (3, 4))
  assert tile.local_auxiliaries == 2
  _assert_ideal(tile)


def test_windowed_six_bit_square_retains_fourteen_auxiliaries():
  boundaries = (3, 4)
  tile = windowed_unsigned_square_tile(6, boundaries)
  assert tile.local_auxiliaries == 14
  assert tile.maximum_absolute_coefficient == 32896
  for value in range(64):
    assignment = _windowed_square_zero_witness(
      tile, 6, boundaries, value
    )
    assert tile.is_valid(assignment)
    assert tile.energy(assignment) == 0
