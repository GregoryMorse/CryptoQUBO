from scripts.search_dyadic_five_state_structured_choices import (
  _candidate_terms,
  _choices_for_terms,
  _monomials,
)


def test_monomial_order_and_count():
  monomials = _monomials()
  assert len(monomials) == 46
  assert monomials[:4] == (0, 1, 2, 4)
  assert all(mask.bit_count() == 2 for mask in monomials[10:])


def test_anf_choice_truth_table():
  assert _choices_for_terms((0,), rows=4) == (1, 1, 1, 1)
  assert _choices_for_terms((1,), rows=4) == (0, 1, 0, 1)
  assert _choices_for_terms((1, 2), rows=4) == (0, 1, 1, 0)
  assert _choices_for_terms((3,), rows=4) == (0, 0, 0, 1)


def test_affine_candidate_family_is_complete():
  candidates = tuple(_candidate_terms("affine", 99))
  assert len(candidates) == 1024
  assert len(set(candidates)) == 1024


def test_sparse_quadratic_candidate_count():
  candidates = tuple(_candidate_terms("sparse-quadratic", 2))
  assert len(candidates) == 1 + 46 + 46 * 45 // 2
