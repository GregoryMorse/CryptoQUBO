from scripts import promote_multiplication_core_certificate as promotion


def test_promotion_adds_only_zero_energy_rows_without_changing_qubo(monkeypatch):
  payload = {
    "first_bits": 1,
    "second_bits": 1,
    "core_size": 1,
    "witness_rows": [0],
    "factor_pairs": [[0, 0]],
    "result": {
      "status": "sat",
      "encoding": {"coefficients": [1, 2, 3]},
    },
  }
  monkeypatch.setattr(
    promotion,
    "rank_extension_rows",
    lambda _: (
      {"row": 4, "minimum_energy": 7},
      {"row": 8, "minimum_energy": 0},
      {"row": 13, "minimum_energy": 0},
    ),
  )
  promoted = promotion.promote_certificate(payload, "seed.json")
  assert promoted["witness_rows"] == (0, 8, 13)
  assert promoted["core_size"] == 3
  assert promoted["promotion"]["covered_rows_added"] == (8, 13)
  assert promoted["result"] == payload["result"]

