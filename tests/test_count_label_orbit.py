from itertools import product
import numpy as np
import pytest
from compiler.count_label_orbit import coefficients, transition


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_nontrivial_count_label_shear_is_exact_on_every_cared_input():
    result = transition(cube(3), [0, 1, 1, 1], [2, -1, -1, 1])
    assert result['R_coefficients'] == [1, -1, -1, 0]
    assert result['R_care_range'] == [-1, 1]
    assert result['unimodular_triangular_integer_shear']


def test_wrong_parities_and_invalid_count_ranges_are_rejected():
    with pytest.raises(ValueError, match='parities'):
        coefficients([0, 1, 1, 1], [0, 1, 1, 0])
    with pytest.raises(ValueError, match='in0..3'):
        transition(cube(3), [0, 1, 1, 1], [4, -1, -1, 1])


def test_root_identity_is_an_integer_identity_not_a_fitted_energy_equality():
    old, new = [0, 1, 1, 1], [2, -1, -1, 1]
    R = coefficients(old, new)
    def value(f, x):
        return f[0]+sum(a*b for a, b in zip(f[1:], x))
    for x in product((-2, 0, 3), repeat=3):
        for z in (-3, 0, 1, 4):
            before = value(old, x)-2*z
            after = value(new, x)-2*(z+value(R, x))
            assert before == after
