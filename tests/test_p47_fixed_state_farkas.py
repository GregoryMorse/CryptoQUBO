import json
from pathlib import Path

from compiler.atom_qubo import qubo_features


ROOT = Path(__file__).resolve().parents[1]


def test_p47_trade_coloring_rejection_has_exact_farkas_certificate():
  payload = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_state2_trade_fixed_farkas.json"
    ).read_text(encoding="utf-8")
  )
  assert payload["modulus"] == 47
  assert payload["state_width"] == 2
  assert payload["variable_count"] == 20
  assert payload["coefficient_count"] == 211
  assert payload["support_rows"] == len(payload["rows"]) == 145
  assert payload["upper_rows"] == 32
  assert payload["lower_rows"] == 113
  assert payload["zero_moments_verified"] is True

  moments = [0] * payload["coefficient_count"]
  contradiction = 0
  for row in payload["rows"]:
    bits = tuple(
      (row["lifted_row"] >> shift) & 1
      for shift in range(payload["variable_count"] - 1, -1, -1)
    )
    for index, feature in enumerate(qubo_features(bits)):
      moments[index] += row["weight"] * feature
    contradiction += row["weight"] * row["rhs"]
    assert row["state"] == 0
    assert row["state_bits"] == [0, 0]

  assert not any(moments)
  assert contradiction == payload["contradiction_rhs"] == -900_273_881
