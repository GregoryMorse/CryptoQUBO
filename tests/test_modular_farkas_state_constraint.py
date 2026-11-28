from scripts.analyze_modular_farkas_state_constraint import (
  derive_state_constraint,
)


def test_weighted_state_projection_matches_lower_subsets():
  # The upper weight two can be matched only by selecting both lower rows.
  # This exercises unequal side sizes and non-unit exact weights.
  payload = {
    "modulus": 3,
    "residue_bits": 2,
    "rows": [
      {
        "kind": "upper", "weight": 2,
        "x": 1, "y": 1, "q": 0, "q_bits": [0],
      },
      {
        "kind": "lower", "weight": -1,
        "x": 1, "y": 1, "q": 0, "q_bits": [0],
      },
      {
        "kind": "lower", "weight": -1,
        "x": 1, "y": 1, "q": 0, "q_bits": [0],
      },
    ],
  }
  result = derive_state_constraint(payload)
  assert result["valid_weights"] == (2,)
  assert result["invalid_weights"] == (1, 1)
  assert result["forbidden_colorings"] == (0, 1)
  assert tuple(
    item["matching_lower_mask"]
    for item in result["forbidden_constraints"]
  ) == (0, 3)
