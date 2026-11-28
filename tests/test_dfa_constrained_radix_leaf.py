import numpy as np

from scripts.search_dfa_constrained_radix_leaf import (
  accepted_words,
  enumerate_dfa_languages,
  relation_rows,
  verify_shared_leaf,
)
from scripts.scan_modular_basis_pair_catalog import qubo_features


def test_dfa_enumerator_deduplicates_languages_and_keeps_full_language():
  languages = list(enumerate_dfa_languages(5, 2))
  masks = [item["language"] for item in languages]
  assert len(masks) == len(set(masks))
  assert (1 << 32) - 1 in masks
  assert all(item["states"] <= 2 for item in languages)


def test_accepted_words_roundtrip():
  mask = sum(1 << word for word in (0, 3, 7, 19))
  assert accepted_words(mask, 5) == (0, 3, 7, 19)


def test_shared_leaf_contract_allows_rejected_rows_to_be_zero():
  # Q=(x-y)^2 with coefficients x+y-2xy, no constant.  Accept only the
  # two equal assignments as a toy semantic group; rejected rows need merely
  # stay nonnegative and are permitted to share zero if the automaton rejects.
  rows = np.arange(4, dtype=np.uint64)
  bits = ((
    rows[:, None] >> np.arange(2, dtype=np.uint64)[None, :]
  ) & 1).astype(np.int8)
  features = qubo_features(bits)
  assert verify_shared_leaf(
    features, np.asarray([1, 2]), [np.asarray([0, 3])], (1, 1, -2, 0)
  )


def test_relation_requires_unit_coverage():
  assert relation_rows(11, (1, 2, 4, 6), (1, 2, 4, 6), 1, 1) is None
