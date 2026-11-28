from scripts.optimize_maxq2_component_excess import degree_excess


def encode(left, right, left_width):
  return int(left) + (int(right) << left_width)


def test_matching_has_zero_excess():
  rows = [encode(1, 1, 3), encode(2, 3, 3), encode(7, 6, 3)]
  assert degree_excess(rows, 3) == 0


def test_tree_redundancy_equals_degree_excess():
  # Three-edge star: one component, hence K-C=2.
  rows = [encode(1, right, 3) for right in (1, 2, 3)]
  assert degree_excess(rows, 3) == 2


def test_cycle_has_extra_degree_excess():
  rows = [
    encode(1, 1, 3), encode(1, 2, 3),
    encode(2, 1, 3), encode(2, 2, 3),
  ]
  assert degree_excess(rows, 3) == 4
