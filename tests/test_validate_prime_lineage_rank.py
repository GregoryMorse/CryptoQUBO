from scripts.validate_prime_lineage_rank import lineage_score


def test_small_parent_blocks_rank_before_whole_parent_extensions():
  small = (11, 16, 0, 2, (5, 11), {})
  whole = (43, 43, 1, 1, (43,), {})
  assert lineage_score(small, small) < lineage_score(whole, whole)


def test_mixed_operand_score_tracks_the_worst_parent_scale_first():
  low = (5, 8, 1, 2, (3, 5), {})
  medium = (11, 16, 0, 2, (5, 11), {})
  high = (17, 20, 1, 2, (3, 17), {})
  assert lineage_score(low, medium) < lineage_score(low, high)
