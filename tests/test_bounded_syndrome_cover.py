from itertools import combinations
import pytest
from compiler.bounded_syndrome_cover import minimum_cover


def test_every_small_target_matches_literal_exhaustion_with_dependent_generators():
    generators = (1, 2, 3, 4, 7, 8, 13)
    literal = {}
    for word in range(1 << len(generators)):
        code = 0
        for i, value in enumerate(generators):
            if word >> i & 1:
                code ^= value
        literal[code] = min(literal.get(code, len(generators)+1), word.bit_count())
    for target, weight in literal.items():
        r = minimum_cover(generators, target)
        assert r['minimum'] == weight


def test_high_rank_does_not_allocate_a_full_truth_table():
    generators = tuple(1 << i for i in range(23))
    r = minimum_cover(generators, sum(1 << i for i in range(7)))
    assert r['minimum'] == 7
    assert r['exact_half_states'] == sum(len(list(combinations(range(23), k))) for k in range(5))
    assert minimum_cover(generators, (1 << 9)-1)['word'] is None


def test_duplicate_or_zero_generators_are_rejected():
    for generators in ((0, 1), (1, 1)):
        with pytest.raises(ValueError, match='distinct'):
            minimum_cover(generators, 1)
