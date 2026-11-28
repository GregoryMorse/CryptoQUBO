from itertools import product
import random
from compiler.two_count_clique_linearization import pair_rows, clique, selected_representatives
from compiler.conditional_count_augmentation import family


def test_conditional_target_and_template_projection_matches_all_small_masks():
    rng = random.Random(2040)
    rows = pair_rows([1, 2, 4, 8, 16, 32], 4)
    templates = [1, 32]
    for _ in range(20):
        target, difference = rng.randrange(64), rng.randrange(16)
        expected = set()
        for a, selected in product(range(16), range(4)):
            value = clique(rows, a) ^ clique(rows, a ^ difference)
            for j, t in enumerate(templates):
                if selected >> j & 1:
                    value ^= t
            if value == target and selected.bit_count() <= 1:
                expected.add(selected)
        actual = family(rows, templates, target, difference, maximum_known=1)
        assert (set() if actual is None else {w >> 4 for w in actual['representatives']}) == expected
        if actual:
            for word in actual['representatives']:
                a, selected = word & 15, word >> 4
                value = clique(rows, a) ^ clique(rows, a ^ difference)
                for j, t in enumerate(templates):
                    if selected >> j & 1:
                        value ^= t
                assert value == target


def test_projection_guard_default_is_preserved_and_larger_mode_is_explicit():
    import pytest
    kernel = [1 << (3+j) for j in range(9)]
    with pytest.raises(ValueError):
        selected_representatives(0, kernel, 3)
    words = selected_representatives(0, kernel, 3, maximum_projection_rank=9)
    assert len(words) == 512 and {w >> 3 for w in words} == set(range(512))
