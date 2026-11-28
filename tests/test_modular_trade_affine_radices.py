import json
from pathlib import Path

from scripts.analyze_modular_trade_affine_radices import affine_bases


ROOT = Path(__file__).resolve().parents[1]


def test_small_affine_basis_enumeration_includes_shifted_only_basis():
  candidates = set(affine_bases(3, 4))
  assert ((1, 1, 1), 0) in candidates
  assert ((2, 2, 3), 2) in candidates
  assert ((2, 2, 3), 0) not in candidates


def test_p47_six_bit_affine_signed_family_has_no_stateless_trade_witness():
  artifact = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p47_trade_affine_radix_evasion.json"
    ).read_text(encoding="utf-8")
  )
  records = artifact["records"]
  assert artifact["maximum_absolute_weight"] == 45
  assert artifact["affine_basis_interval_count"] == 3533
  assert artifact["state_width_histogram"] == {
    "0": 0,
    "unresolved": 3533,
  }
  assert sum(record["subset_offset"] == 0 for record in records) == 281
  for record in records:
    basis = tuple(record["basis"])
    offset = record["subset_offset"]
    assert tuple(sorted(basis)) == basis
    assert all(1 <= weight <= 45 for weight in basis)
    subset_sums = {
      sum(weight for bit, weight in enumerate(basis) if (mask >> bit) & 1)
      for mask in range(1 << 6)
    }
    assert set(range(offset, offset + 46)) <= subset_sums
    assert record["minimum_trade_state_bits"] is None


def test_p31_five_bit_affine_signed_family_has_eight_trade_candidates():
  artifact = json.loads(
    (
      ROOT / "research_results" / "linear_leaf"
      / "p31_trade_affine_radix_evasion.json"
    ).read_text(encoding="utf-8")
  )
  assert artifact["trade_count"] == 0
  assert artifact["affine_basis_interval_count"] == 8
  assert artifact["state_width_histogram"] == {"0": 8, "unresolved": 0}
  assert {
    (tuple(record["basis"]), record["subset_offset"])
    for record in artifact["records"]
  } == {
    ((1, 2, 4, 7, 15), 0),
    ((1, 2, 4, 8, 14), 0),
    ((1, 2, 4, 8, 15), 0),
    ((1, 2, 4, 8, 15), 1),
    ((1, 2, 4, 8, 16), 0),
    ((1, 2, 4, 8, 16), 1),
    ((1, 2, 4, 8, 16), 2),
    ((2, 3, 4, 8, 16), 2),
  }
