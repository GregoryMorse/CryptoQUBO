from scripts.rank_dyadic_radices import (
  dyadic_deviation,
  rank_dyadic_radices,
)


def test_p47_catalog_radix_is_unique_best_dyadic_chain():
  ranked = rank_dyadic_radices(47, 7, limit=2)
  assert ranked[0]["basis"] == [1, 1, 1, 3, 6, 12, 23]
  assert ranked[0]["dyadic_deviation"] < ranked[1]["dyadic_deviation"]


def test_dyadic_predictor_generates_new_q16_winners():
  assert rank_dyadic_radices(29, 6, limit=1)[0]["basis"] == [
    1, 1, 1, 4, 7, 15,
  ]
  assert rank_dyadic_radices(31, 6, limit=1)[0]["basis"] == [
    1, 1, 1, 4, 8, 16,
  ]


def test_deviation_is_exact_and_scale_normalized():
  assert dyadic_deviation((1, 1, 1, 4, 8, 16)) == 0
