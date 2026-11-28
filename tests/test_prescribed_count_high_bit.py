from itertools import product
import numpy as np
from compiler.integer_count_range import prepare, fit_prescribed_high_bit


def test_low_bits_are_synthesized_instead_of_copying_source_count_heights():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    high = (B.sum(axis=1) >= 2).astype(np.int64)
    result = fit_prescribed_high_bit(prepare(B), high, seconds=1)
    assert result['form'] is not None
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    assert np.array_equal((A @ np.asarray(result['form']))//2, high)


def test_non_threshold_bit_is_not_claimed_solved_by_a_fractional_relaxation():
    B = np.asarray(list(product(range(2), repeat=2)), dtype=np.int64)
    result = fit_prescribed_high_bit(prepare(B), B[:, 0] ^ B[:, 1], seconds=1)
    assert result['form'] is None
    assert result['coefficient_cap_used'] is False
