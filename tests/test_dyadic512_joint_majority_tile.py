from scripts.export_dyadic_compiler_leaf import graph_metrics
from scripts.audit_dyadic512_matched_pair_lifts import (
  affine_span_masks,
  inherited_rows,
)
from scripts.search_dyadic512_joint_majority_tile import graph_relation


def test_joint_relation_accepts_exact_majority_graph():
  right = (1, 1, 0, 0, 1)
  outputs = (1, 1, 1, 0)
  assert graph_relation((*right, *right, *outputs), ())


def test_joint_relation_rejects_copy_and_output_errors():
  right = (1, 1, 0, 0, 1)
  outputs = (1, 1, 1, 0)
  assert not graph_relation(((0, *right[1:]), *right, *outputs), ())
  assert not graph_relation((*right, *right, 0, *outputs[1:]), ())


def test_joint_relation_enforces_requested_clones():
  base = (0,) * 14
  assert graph_relation((*base, 0), (3,))
  assert not graph_relation((*base, 1), (3,))


def test_graph_metrics_uses_standard_coefficient_order():
  # Two variables: two linear fields, one pair, one constant.
  assert graph_metrics((1, 0, -2, 1), 2) == {
    "nonzero_coefficients": 3,
    "quadratic_couplers": 1,
    "maximum_logical_degree": 1,
    "coefficient_l1": 4,
  }


def test_modulus_256_zero_chart_has_1024_distinct_affine_lifts():
  rows, errors = inherited_rows()
  assert len(rows) == len(errors) == 128
  assert len(rows[0]) == 18
  assert len(affine_span_masks(rows)) == 1024
