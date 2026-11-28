from itertools import product
from random import Random
import pytest
from compiler.count_retirement_geometry import same_parity_affine_phase


def test_signed_integer_count_forms_transfer_with_either_constant_parity():
    rng = Random(2198)
    for _ in range(80):
        first = [rng.randrange(-10, 11) for _ in range(6)]
        second = [rng.randrange(-10, 11), *[v+2*rng.randrange(-4, 5) for v in first[1:]]]
        phase = same_parity_affine_phase(first, second)
        for bits in product(range(2), repeat=5):
            a = first[0]+sum(x*y for x, y in zip(first[1:], bits))
            b = second[0]+sum(x*y for x, y in zip(second[1:], bits))
            p = (phase[0]+sum(x*y for x, y in zip(phase[1:], bits))) % 2
            assert ((a//2) ^ (b//2)) & 1 == p


def test_changed_variable_parity_is_not_accepted_as_a_polish_transfer():
    with pytest.raises(ValueError, match='identical variable parities'):
        same_parity_affine_phase([0, 1], [0, 2])
