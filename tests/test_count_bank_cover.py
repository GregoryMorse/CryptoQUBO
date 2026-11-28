import random
import pytest
from compiler.count_bank_cover import minimum_up_to_six


def test_meet_in_middle_matches_complete_small_bank_enumeration():
    rng = random.Random(2074)
    for width in range(1, 10):
        for _ in range(8):
            columns = [rng.randrange(1, 32) for _ in range(width)]
            target = rng.randrange(32)
            sizes = []
            for word in range(1 << width):
                value = 0
                for i, c in enumerate(columns):
                    if word >> i & 1:
                        value ^= c
                if value == target:
                    sizes.append(word.bit_count())
            expected = min(sizes, default=None)
            result = minimum_up_to_six(columns, target)
            assert result['minimum_cardinality_up_to6'] == (expected if expected is not None and expected <= 6 else None)


def test_seven_independent_columns_are_not_misreported_as_a_six_cell_cover():
    columns = [1 << i for i in range(7)]
    result = minimum_up_to_six(columns, 127)
    assert result['no_up_to6_cover_in_THIS_finite_bank'] and result['selected'] is None
    assert minimum_up_to_six(columns, 0)['selected'] == []


def test_unbounded_or_invalid_columns_are_rejected():
    for columns in ([], [0], [-1], [True], [1]*65):
        with pytest.raises(ValueError, match='finite-bank'):
            minimum_up_to_six(columns, 1)
