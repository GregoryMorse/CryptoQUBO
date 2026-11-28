from compiler.multiplication_qubo import _THREE_BY_FOUR_SEVEN_AUX_LABELS
from scripts.search_mul3x4_six_aux_alternating import (
  _project_label,
  six_bit_perfect_hash,
)


def test_drop_zero_has_only_four_collisions_to_repair():
  labels = set(_THREE_BY_FOUR_SEVEN_AUX_LABELS)
  projected = {_project_label(label, 0) for label in labels}
  assert len(labels) == 41
  assert len(projected) == 37


def test_perfect_hash_repairs_every_projection_injectively():
  labels = set(_THREE_BY_FOUR_SEVEN_AUX_LABELS)
  for omitted in range(7):
    mapping = six_bit_perfect_hash(omitted, seed=1900 + omitted)
    assert set(mapping) == labels
    assert len(set(mapping.values())) == 41
    assert all(0 <= value < 64 for value in mapping.values())
