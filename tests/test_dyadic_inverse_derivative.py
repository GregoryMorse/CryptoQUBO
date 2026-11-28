import pytest
from compiler.dyadic_inverse_derivative import (
    inverse_after_step, odd_square_mod64, negative_odd_square_bit5,
    row_signature_degrees,
)


def test_all_odd_six_bit_square_values():
    for x in range(-127, 256, 2):
        assert odd_square_mod64(x) == x*x % 64
        assert negative_odd_square_bit5(x) == ((-x*x) % 64) >> 5


def test_every_small_dyadic_inverse_derivative():
    for r in range(2, 11):
        m = 1 << r
        for s in range((r+1)//2, r):
            for y in range(1, m, 2):
                x = pow(y, -1, m)
                actual = inverse_after_step(x, s, r)
                assert actual == pow((y+(1 << s)) % m, -1, m)


def test_signature_checks_all_quadratic_columns_not_just_a_bank():
    assert row_signature_degrees(list(range(8)), 3)[
        'annihilates_every_degree_at_most_two_column']
    pair = row_signature_degrees([0, 1], 3)
    assert pair['linear_parities'] == [1, 0, 0]
    plane = row_signature_degrees([0, 1, 2, 3], 3)
    assert plane['nonzero_quadratic_parity_pairs'] == [[0, 1]]
    assert not plane['annihilates_every_degree_at_most_two_column']


def test_invalid_derivatives_and_duplicate_rows_are_rejected():
    with pytest.raises(ValueError):
        inverse_after_step(3, 2, 7)
    with pytest.raises(ValueError):
        inverse_after_step(4, 4, 7)
    with pytest.raises(ValueError):
        odd_square_mod64(2)
    with pytest.raises(ValueError):
        row_signature_degrees([0, 0], 3)
