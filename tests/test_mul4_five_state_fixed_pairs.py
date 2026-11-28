from scripts.exhaust_mul4_five_state_fixed_pairs import (
  mul4_cross_candidate_pairs,
  mul4_learned_candidate_pairs,
  mul4_structural_candidate_pairs,
)
from scripts.search_mul4_streaming_continuation import (
  mul4_five_state_continuation_problem,
)


def test_mul4_structural_library_has_190_unique_pairs():
  pairs = mul4_structural_candidate_pairs()
  assert len(pairs) == 190
  assert len(set(pairs)) == 190
  assert all(first < second for first, second in pairs)

  _table, _care, candidates = mul4_five_state_continuation_problem(
    (0, 1, 2, 3, 4), include_learned_candidates=True
  )
  assert len(candidates) == 34


def test_mul4_transferred_and_cross_pair_libraries_are_complete():
  learned = mul4_learned_candidate_pairs()
  cross = mul4_cross_candidate_pairs()
  assert len(learned) == 91
  assert len(set(learned)) == 91
  assert all(20 <= first < second < 34 for first, second in learned)
  assert len(cross) == 280
  assert len(set(cross)) == 280
  assert all(0 <= first < 20 <= second < 34 for first, second in cross)
