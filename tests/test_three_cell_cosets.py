from itertools import combinations
import random
import pytest
from compiler.three_cell_cosets import best_three


def test_three_cells_can_replace_four_even_when_no_pair_can():
    r = best_three([1, 2, 4, 8], [(63, 'third')], [(16, 'A'), (32, 'B')])
    assert r['best_retired_count'] == 4
    assert r['best']['selected'] == [0, 1, 2, 3]
    assert r['best']['codes'][0] ^ r['best']['codes'][1] ^ r['best']['codes'][2] == 15


def test_exact_small_random_banks_match_all_pairs_times_all_thirds():
    rng = random.Random(2090)
    for _ in range(30):
        values = list(dict.fromkeys(rng.randrange(1, 512) for _ in range(30)))
        thirds = list(dict.fromkeys(rng.randrange(1, 512) for _ in range(8)))
        expected = max(((a ^ b ^ c).bit_count() for a, b in combinations(values, 2)
                        for c in thirds if (a ^ b ^ c) < 32), default=0)
        expected = expected if expected >= 4 else 0
        r = best_three([1, 2, 4, 8, 16], [(c, i) for i, c in enumerate(thirds)],
                       ((c, i) for i, c in enumerate(values)))
        assert r['best_retired_count'] == expected
        assert r['complete_declared_iterator'] or r.get('early_stop_at_universal_retirement_upper_bound')


def test_work_limit_is_not_reported_as_an_exclusion():
    r = best_three([1, 2, 4, 8], [(64, 'third')], [(16, 'A'), (17, 'B'), (18, 'C')],
                   maximum_comparisons=1)
    assert r['work_budget_exhausted_NOT_infeasibility']
    assert not r['complete_declared_iterator']


def test_identical_full_classes_are_not_counted_as_distinct_choices():
    r = best_three([1, 2, 4, 8], [(64, 'third')], [(16, 'A'), (16, 'duplicate'), (32, 'B')])
    assert r['cells_processed'] == 3 and r['distinct_cell_classes'] == 2
    assert r['complete_declared_iterator']


def test_dependent_old_states_are_rejected():
    with pytest.raises(ValueError, match='independent'):
        best_three([1, 2, 3, 4], [(8, 'third')], [(16, 'A')])
