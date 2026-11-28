from itertools import combinations, product
import random
from compiler.two_count_clique_linearization import (
    pair_rows, clique, cross_columns, linear_family, selected_representatives, fixed_difference_geometry)


def xor_selected(columns, word):
    value = 0
    for i, column in enumerate(columns):
        if word >> i & 1:
            value ^= column
    return value


def test_fixed_difference_identity_for_all_four_bit_masks():
    rows = pair_rows([3, 5, 9, 17, 33, 65], 4)
    for a, b in product(range(16), repeat=2):
        c = a ^ b
        assert clique(rows, a) ^ clique(rows, b) == clique(rows, c) ^ xor_selected(cross_columns(rows, c), a)


def test_conditional_linear_family_is_complete_against_bruteforce():
    rng = random.Random(2008)
    for _ in range(40):
        columns = [rng.randrange(16) for _ in range(6)]
        target = rng.randrange(16)
        expected = {w for w in range(64) if xor_selected(columns, w) == target}
        family = linear_family(columns, target)
        if not expected:
            assert family is None
            continue
        particular, kernel = family
        actual = {particular}
        for vector in kernel:
            actual.update(v ^ vector for v in tuple(actual))
        assert actual == expected and len(actual) == 1 << len(kernel)
        representatives = selected_representatives(particular, kernel, 3)
        assert {w >> 3 for w in representatives} == {w >> 3 for w in expected}


def test_four_product_control_found_without_SAT():
    pairs = list(combinations(range(4), 2))
    q = [1 << i for i in range(6)]
    rows = pair_rows(q, 4)
    old = [q[pairs.index(pair)] for pair in ((0, 1), (0, 2), (1, 2), (2, 3))]
    result = fixed_difference_geometry(rows, old, 0b0111 ^ 0b1100)
    assert result is not None
    assert any(w >> 4 == 15 for w in result['representatives'])
    for word in result['representatives']:
        a = word & 15
        b = a ^ 0b1011
        assert clique(rows, a) ^ clique(rows, b) == xor_selected(old, word >> 4)
