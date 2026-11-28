from compiler.arithmetic_boundary_chambers import (
  central_arrangement_region_bound,
  enumerate_central_chambers,
  exact_central_arrangement_region_count,
  modular_inverse_boundary_points,
)


def test_moment_curve_reaches_the_general_position_region_bound():
  points = tuple((1, value, value ** 2, value ** 3) for value in range(1, 7))
  masks = enumerate_central_chambers(points)
  assert len(masks) == central_arrangement_region_bound(6, 4) == 52
  assert exact_central_arrangement_region_count(points) == 52
  full = (1 << len(points)) - 1
  assert {mask ^ full for mask in masks} == set(masks)


def test_modular_points_are_exact_determinant_one_rows():
  modulus = 13
  points = modular_inverse_boundary_points(modulus)
  assert len(points) == modulus - 1
  for _one, left, right, quotient in points:
    assert left * right - modulus * quotient == 1
