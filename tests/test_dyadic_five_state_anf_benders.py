from math import comb

from scripts.search_dyadic_five_state_anf_benders import (
  _anf_masks,
  _truth_from_coefficients,
)


def test_anf_mask_counts():
  assert len(_anf_masks(9, 1)) == 10
  assert len(_anf_masks(9, 2)) == 1 + 9 + comb(9, 2)
  assert len(_anf_masks(9, 3)) == 1 + 9 + comb(9, 2) + comb(9, 3)


def test_truth_from_coefficients():
  masks = (0, 1, 2, 3)
  assert _truth_from_coefficients((1, 0, 0, 0), masks, 4) == (1, 1, 1, 1)
  assert _truth_from_coefficients((0, 1, 1, 0), masks, 4) == (0, 1, 1, 0)
  assert _truth_from_coefficients((0, 0, 0, 1), masks, 4) == (0, 0, 0, 1)
