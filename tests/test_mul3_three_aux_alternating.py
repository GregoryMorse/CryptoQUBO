import json

from compiler.multiplication_qubo import three_by_three_four_aux_masks
from scripts.search_mul3_three_aux_alternating import three_column_seed


def source_columns():
  return [
    [(mask >> row) & 1 for row in range(1 << 12)]
    for mask in three_by_three_four_aux_masks()
  ]


def test_three_column_seed_accepts_top_level_exactification(tmp_path):
  path = tmp_path / "certificate.json"
  path.write_text(json.dumps({"auxiliary_truth_columns": source_columns()}))
  seed = three_column_seed(path, 2)
  assert len(seed) == 3
  assert all(len(column) == 1 << 12 for column in seed)


def test_three_column_seed_supports_every_linear_quotient(tmp_path):
  path = tmp_path / "certificate.json"
  path.write_text(json.dumps({"auxiliary_truth_columns": source_columns()}))
  for direction in range(1, 16):
    seed = three_column_seed(path, 0, direction)
    assert len(seed) == 3
    assert all(len(column) == 1 << 12 for column in seed)
