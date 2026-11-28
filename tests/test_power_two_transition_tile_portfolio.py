from scripts.search_power_two_transition_tile_portfolio import triples


def test_transition_triples_choose_one_positive_and_two_negatives():
  result = triples((1, 2, 3, 4, 5))
  assert len(result) == 30
  assert len(set(result)) == 30
  assert all(len(set(triple)) == 3 for triple in result)
  assert (1, 2, 3) in result
  assert (2, 1, 3) in result
