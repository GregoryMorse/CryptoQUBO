from scripts.analyze_canonical_zero_field_family import (
  weight_local_diagnostic,
)


def test_weight_local_diagnostic_detects_duplicate_weight_breaking():
  payload = {
    "left_basis": [1, 1],
    "right_basis": [2, 2],
    "coupling_matrix": [
      [0, 1, 3, 5],
      [1, 0, 7, 9],
      [3, 7, 0, 2],
      [5, 9, 2, 0],
    ],
  }
  result = weight_local_diagnostic(payload)
  assert result["couplings"] == 6
  assert result["weight_classes"] == 3
  assert result["relative_residual_frobenius"] > 0
