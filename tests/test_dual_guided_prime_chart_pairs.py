import pytest
from scripts.search_dual_guided_prime_chart_pairs import ranked_pairs, replace_pair, extended_constraint_basis, equal_weight_neighbors
from scripts.recover_inequality_metric_prime import recovery_blends


def test_pair_ranking_uses_the_combined_even_energy_multiplier():
    # Individual magnitudes are gauge-dependent; the pair sums are not.
    words = [1, 2, 5, 6]
    first = ranked_pairs(words, [(1, -100), (6, 99), (2, -2), (5, 0)], 3)
    second = ranked_pairs(words, [(1, 7), (6, -8), (2, 10), (5, -12)], 3)
    assert first == second == [(-2, 2, 5), (-1, 1, 6)]


def test_pair_replacement_removes_both_old_rows_and_adds_both_new_rows():
    assert replace_pair([1, 2, 5, 6], (1, 6), 0, 3) == (0, 2, 5, 7)
    with pytest.raises(ValueError, match='complementary'):
        replace_pair([1, 2, 5, 6], (1, 5), 0, 3)
    with pytest.raises(ValueError, match='collapsed'):
        replace_pair([1, 2, 5, 6], (1, 6), 2, 3)


def test_pair_ranker_rejects_missing_complement_or_unknown_dual_row():
    with pytest.raises(ValueError, match='complement-closed'):
        ranked_pairs([1, 2, 6], [], 3)
    with pytest.raises(ValueError, match='source-bound'):
        ranked_pairs([1, 6], [(2, -1)], 3)


def test_off_chart_reference_cannot_be_mixed_into_a_new_chart_target():
    assert recovery_blends(True) == (0.,)
    assert recovery_blends(False) == (0., .125, .25, .5, .75)


def test_original_basis_is_extended_only_with_basic_new_arithmetic_slacks():
    assert extended_constraint_basis({'R0': -1, 'R1': 0}, ['R0', 'R1', 'R2']) == [-1, 0, 0]
    with pytest.raises(ValueError, match='unexpectedly removed'):
        extended_constraint_basis({'R0': -1}, ['R2'])


def test_equal_weight_generators_preserve_each_operand_not_just_product():
    left = [1, 1]; right = [1, 1]
    assert equal_weight_neighbors(5, left, right, 7) == [6, 9]
    decode = lambda w: (sum(v*((w >> i)&1) for i, v in enumerate(left))%7,
                        sum(v*((w >> (2+i))&1) for i, v in enumerate(right))%7)
    for word in range(16):
        assert all(decode(other) == decode(word)
                   for other in equal_weight_neighbors(word, left, right, 7))
    assert equal_weight_neighbors(3, left, right, 7) == []
