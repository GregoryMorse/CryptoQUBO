from scripts.profile_crt_reconstruction import (
  coordinate_signed_digit_projection,
  coordinate_projection,
  measured_case,
  rectangular_carry_projection,
  tree_carry_projection,
  tree_signed_digit_projection,
)


def test_coordinate_projection_matches_exact_small_component():
  measured = measured_case(8, "coordinate")["components"]["reconstruction"]
  projected = coordinate_projection(8)
  assert measured["active_variables"] == projected["reconstruction_variables"]
  assert measured["quadratic_terms"] == projected[
    "reconstruction_quadratic_terms"
  ]
  assert measured["maximum_absolute_coefficient_excluding_offset"] == (
    projected["reconstruction_maxQ"]
  )


def test_large_projection_keeps_conditional_claim_separate():
  projected = coordinate_projection(4096)
  assert projected["primes"] == 419
  assert projected["conditional_compact_total_variables"] == 21428
  assert projected["conditional_compact_total_variables"] < projected[
    "ordinary_total_variables"
  ]
  assert projected["reconstruction_coefficient_bits"] == 8242
  assert projected["carry_input_bit_occurrences"] > 4096 * 4096
  assert projected["binary_carry_variables"] < projected[
    "carry_input_bit_occurrences"
  ]
  assert projected["binary_carry_variables"] < 4096 * 4096
  assert projected["binary_carry_coefficient_bits_upper_bound"] < 64
  assert projected["conditional_compact_binary_carry_total_variables"] == (
    projected["conditional_compact_total_variables"]
    + projected["binary_carry_variables"]
  )


def test_product_tree_carry_projection_counts_both_factor_trees():
  projected = tree_carry_projection(64)
  assert projected["relations"] > 0
  assert projected["weighted_variable_uses"] > projected["relations"]
  assert projected["carry_input_bit_occurrences"] >= projected[
    "weighted_variable_uses"
  ]


def test_rectangular_width_trades_carries_for_precision():
  one = rectangular_carry_projection(4096, 1)
  two = rectangular_carry_projection(4096, 2)
  three = rectangular_carry_projection(4096, 3)
  base = coordinate_projection(4096)
  assert one["carry_variables"] == base["binary_carry_variables"]
  assert one["coefficient_upper_bound"] == base[
    "binary_carry_maxQ_upper_bound"
  ]
  assert one["quadratic_terms_upper_bound"] == base[
    "binary_carry_quadratic_terms_upper_bound"
  ]
  assert one["carry_variables"] > two["carry_variables"] > three[
    "carry_variables"
  ]
  assert one["coefficient_upper_bound"] < two[
    "coefficient_upper_bound"
  ] < three["coefficient_upper_bound"]


def test_rectangular_projection_rejects_invalid_width():
  try:
    rectangular_carry_projection(64, 0)
  except ValueError:
    pass
  else:
    raise AssertionError("zero block width was accepted")


def test_product_tree_signed_digit_projection_is_a_qualified_upper_bound():
  projected = tree_signed_digit_projection(64)
  assert projected["relations"] > 0
  assert projected["naf_word_additions"] >= projected["relations"]
  assert projected["naf_constant_digits"] <= projected[
    "binary_constant_digits"
  ]
  assert projected["naf_bit_adder_sites_upper_bound"] > 0
  assert "not a QUBO count" in projected["qualification"]


def test_coordinate_naf_reduces_digit_incidence_exactly():
  projected = coordinate_signed_digit_projection(64)
  assert projected["naf"]["digits"] < projected["binary"]["digits"]
  assert 0 < projected["digit_reduction_fraction"] < 1
  assert projected["naf"]["maximum_carry_span"] > 0
  assert projected["centered_prefix"]["maximum_carry_span"] <= projected[
    "naf"
  ]["maximum_carry_span"]
  assert "exact digit" in projected["qualification"]
