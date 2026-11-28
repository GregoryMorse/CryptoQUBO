from scripts.rank_multiplication_core_extensions import rank_extension_rows


def test_extension_ranking_prefers_positive_minimum_then_fewer_zero_labels():
  # Q(z)=z makes every omitted semantic row have energies (0,1). The row
  # order is therefore the deterministic final tie breaker.
  payload = {
    "first_bits": 1,
    "second_bits": 1,
    "witness_rows": [0],
    "result": {
      "status": "sat",
      "encoding": {
        "auxiliary_count": 1,
        # Four semantic bits plus z: constant, five linears, ten pairs.
        "coefficients": [0, 0, 0, 0, 0, 1] + [0] * 10,
      },
    },
  }
  ranking = rank_extension_rows(payload)
  assert tuple(item["row"] for item in ranking) == (4, 8, 13)
  assert all(item["minimum_energy"] == 0 for item in ranking)
  assert all(item["zero_labels"] == 1 for item in ranking)
