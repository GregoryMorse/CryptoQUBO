from scripts.search_mul2x4_three_aux_alternating import quotient_seed


def test_every_four_state_direction_produces_three_columns(tmp_path):
  columns = [[(row >> coordinate) & 1 for row in range(1 << 12)] for coordinate in range(4)]
  certificate = tmp_path / "source.json"
  certificate.write_text(__import__("json").dumps({"auxiliary_truth_columns": columns}))
  for direction in range(1, 16):
    quotient = quotient_seed(certificate, direction)
    assert len(quotient) == 3
    assert all(len(column) == 1 << 12 for column in quotient)
