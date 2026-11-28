import random
from itertools import combinations
import pytest
from compiler.count_cell_cosets import best_pair


def test_coset_hash_matches_every_pair_on_small_random_cell_banks():
    rng = random.Random(2076)
    for _ in range(30):
        old = [1, 2, 4, 8]
        values = [rng.randrange(1, 256) for _ in range(24)]
        expected = max(((a ^ b).bit_count() for a, b in combinations(values, 2) if (a ^ b) < 16), default=0)
        expected = expected if expected >= 3 else 0
        result = best_pair(old, ((c, i) for i, c in enumerate(values)))
        assert result['best_retired_count'] == expected


def test_all_four_old_classes_can_be_replaced_by_two_cells():
    result = best_pair([1, 2, 4, 8], [(16, 'A'), (31, 'B')])
    assert result['best']['selected'] == [0, 1, 2, 3]
    assert result['best']['codes'][0] ^ result['best']['codes'][1] == 15


def test_dependent_old_classes_are_not_given_nonunique_selector_labels():
    with pytest.raises(ValueError, match='independent'):
        best_pair([1, 2, 3], [(7, 'bad')])
