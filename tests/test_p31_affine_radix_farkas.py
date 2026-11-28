import json
from pathlib import Path

from compiler.atom_qubo import qubo_features


ROOT = Path(__file__).resolve().parents[1]


def test_exact_farkas_certificates_close_shifted_p31_affine_radices():
  directory = (
    ROOT / "research_results" / "linear_leaf" / "p31_affine_farkas"
  )
  paths = sorted(directory.glob("*.json"))
  assert len(paths) == 7
  coverage = {}
  for path in paths:
    payload = json.loads(path.read_text(encoding="utf-8"))
    basis = tuple(payload["quotient_weights"])
    offset = payload["quotient_offset"]
    key = basis, offset
    coverage.setdefault(key, set()).add(payload["representation_index"])
    assert payload["zero_moments_verified"]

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
      assert row["quotient_subset_sum"] == row["q"] + offset
    assert not any(moments)
    assert contradiction == payload["contradiction_rhs"] < 0

    for witness in payload["witness_representations"]:
      assert sum(
        weight * bit
        for weight, bit in zip(basis, witness["representation"])
      ) == witness["quotient"] + offset

  assert coverage == {
    ((1, 2, 4, 8, 15), 1): {0, 1, 2, 3},
    ((1, 2, 4, 8, 16), 1): {0},
    ((1, 2, 4, 8, 16), 2): {0},
    ((2, 3, 4, 8, 16), 2): {0},
  }
