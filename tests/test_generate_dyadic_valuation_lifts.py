from scripts.generate_dyadic_valuation_lifts import congruent_lifts, profile


def test_congruent_lifts_preserve_lower_valuation_classes():
  rows = congruent_lifts((1, 2, 4, 8, 16, 32), 64)
  assert len(rows) == 64
  assert all(profile(row) == tuple(range(6)) for row in rows)


def test_observed_right_radices_are_valuation_transversals():
  assert profile((8, 12, 16, 19, 22, 32)) == tuple(range(6))
  assert profile((16, 29, 32, 42, 52, 56, 64)) == tuple(range(7))
  assert profile((4, 11, 16, 32, 64, 128, 248, 254)) == tuple(range(8))
