from scripts.scan_p23_repeated_radix_sector import (
  has_repeated_weight,
  multiplicity_partition,
  sector_accepts,
)


def test_multiplicity_partition():
  assert multiplicity_partition((1, 1, 3, 6, 12)) == (2, 1, 1, 1)
  assert multiplicity_partition((1, 2, 3, 6, 11)) == (1, 1, 1, 1, 1)


def test_repeated_weight_detection():
  assert has_repeated_weight((1, 1, 3, 6, 12))
  assert not has_repeated_weight((1, 2, 3, 6, 11))


def test_sector_predicates():
  repeated = (1, 1, 3, 6, 12)
  distinct = (1, 2, 3, 6, 11)
  assert sector_accepts(repeated, repeated, "both")
  assert not sector_accepts(repeated, distinct, "both")
  assert sector_accepts(repeated, distinct, "either")
  assert not sector_accepts(distinct, distinct, "either")
