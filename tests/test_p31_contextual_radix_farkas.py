import json
from pathlib import Path

from compiler.atom_qubo import qubo_features


ROOT = Path(__file__).resolve().parents[1]


def test_exact_farkas_certificates_cover_every_p31_same_width_radix_witness():
  directory = (
    ROOT / "research_results" / "linear_leaf" / "p31_radix_farkas"
  )
  paths = sorted(directory.glob("*.json"))
  assert [path.name for path in paths] == [
    "124715_r0.json",
    "124814_r0.json",
    "124814_r1.json",
    "124814_r2.json",
    "124814_r3.json",
    "124815_r0.json",
    "124816_r0.json",
  ]
  coverage = {}
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    basis = tuple(payload["quotient_weights"])
    coverage.setdefault(basis, set()).add(payload["representation_index"])
    assert payload["zero_moments_verified"]
    assert payload["contradiction_rhs"] < 0

    moments = None
    contradiction = 0
    variable_count = payload["variable_count"]
    for row in payload["rows"]:
      bits = tuple(
        (row["lifted_row"] >> shift) & 1
        for shift in range(variable_count - 1, -1, -1)
      )
      features = qubo_features(bits)
      if moments is None:
        moments = [0] * len(features)
      for index, feature in enumerate(features):
        moments[index] += row["weight"] * feature
      contradiction += row["weight"] * row["rhs"]
    assert moments is not None and not any(moments)
    assert contradiction == payload["contradiction_rhs"] < 0

    for witness in payload["witness_representations"]:
      assert sum(
        weight * bit
        for weight, bit in zip(basis, witness["representation"])
      ) == witness["quotient"]

  assert coverage == {
    (1, 2, 4, 7, 15): {0},
    (1, 2, 4, 8, 14): {0, 1, 2, 3},
    (1, 2, 4, 8, 15): {0},
    (1, 2, 4, 8, 16): {0},
  }
