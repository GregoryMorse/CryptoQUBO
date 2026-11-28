from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare, verify
from compiler.binary_minor_count_range import binary_problem, from_bits, solve


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_binary_minor_model_matches_every_small_candidate():
    p = prepare(cube(3))
    for parity in product((0, 1), repeat=3):
        data = binary_problem(p, parity)
        for bits in product((0, 1), repeat=4):
            actual = from_bits(p, parity, np.asarray(bits))
            high = data['h']+data['C']@np.asarray(bits)
            assert (actual is not None) == bool(np.all((high == 0) | (high == 1)))
            if actual is not None:
                assert verify(p, parity, actual) and actual[0] % 2 == 0


def test_known_three_input_counter_is_recovered():
    pytest.importorskip('pysat.solvers')
    p = prepare(cube(3))
    result = solve(p, (1, 1, 1), seconds=3)
    assert result['form'] is not None and verify(p, (1, 1, 1), tuple(result['form']))


def test_five_independent_odd_weights_cannot_fit_range_three():
    pytest.importorskip('pysat.solvers')
    result = solve(prepare(cube(5)), (1,)*5, seconds=3)
    assert result['status'] == 'exact_THIS_parity_count_range_excluded'
    assert result['independent_RUP']['empty_clause_verified']


def test_nonunimodular_fast_path_is_rejected_instead_of_relaxed():
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        binary_problem(prepare(B), (1, 1, 1))
