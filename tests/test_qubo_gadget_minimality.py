from scripts.audit_qubo_gadget_minimality import feature_row


def test_feature_order_is_constant_linear_then_quadratic():
  assert feature_row((1, 0, 1)) == (1, 1, 0, 1, 0, 1, 0)
