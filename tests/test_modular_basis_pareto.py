from scripts.summarize_modular_basis_pareto import summarize_records


def _record(variables, maximum, nonzero, l1):
  left = variables // 2
  right = variables - left
  coefficients = [maximum] + [1] * (nonzero - 1)
  coefficients.extend([0] * max(0, l1 - sum(map(abs, coefficients))))
  return {
    "status": "sat",
    "mode": "product",
    "modulus": 23,
    "target": 1,
    "left_basis": [1] * left,
    "right_basis": [1] * right,
    "coefficients": coefficients,
    "max_abs_coefficient": maximum,
    "nonzero_coefficients": nonzero,
  }


def test_expanded_low_coefficient_point_survives_variable_first_winner():
  # The precise coefficient vectors are immaterial; these choices produce
  # the intended (variables, maxQ, nnz, L1) ordering.
  minimum_width = _record(10, 8, 3, 10)
  expanded_lowq = _record(11, 2, 4, 5)
  report = summarize_records((minimum_width, expanded_lowq))["relations"][0]
  assert report["minimum_observed"]["metrics"][0] == 10
  assert report["maxQ2_minimum_observed"]["metrics"][0] == 11
  assert report["observed_e2_upper_bound"] == 1
  assert len(report["pareto_metrics"]) == 2
