from itertools import product
import random
from compiler.binary_count_packets import gray_sum_two_counts_plus_bit, coordinates_if_in_span
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def test_all_scalar_and_packed_seven_input_count_gray_outputs():
    packed = [0]*5
    expected = 0
    for index, (a, b, w) in enumerate(product(range(4), range(4), range(2))):
        bits = [a & 1, a >> 1, b & 1, b >> 1, w]
        total = a+b+w
        out = ((total//2) & 1) ^ ((total//4) & 1)
        assert gray_sum_two_counts_plus_bit(*bits) == out
        assert out == int(2 <= total <= 5)
        for j, bit in enumerate(bits):
            packed[j] |= bit << index
        expected |= out << index
    assert gray_sum_two_counts_plus_bit(*packed) == expected


def test_fast_membership_matches_full_canonical_reduction_without_replacing_it():
    rng = random.Random(2078)
    for _ in range(30):
        columns = [rng.randrange(1, 1024) for _ in range(7)]
        span = BinarySpan(columns)
        for value in range(128):
            result = coordinates_if_in_span(span.basis, value)
            assert (result is None) == bool(span.reduce(value)[0])
            if result is not None:
                actual = 0
                for j, c in enumerate(columns):
                    if result >> j & 1:
                        actual ^= c
                assert actual == value
