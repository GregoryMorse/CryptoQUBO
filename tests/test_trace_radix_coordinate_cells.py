import numpy as np
import pytest
from scripts.search_trace_radix_coordinate_cells import coordinate_case, digit_radices


@pytest.mark.parametrize('r', [7, 8, 9, 10, 11])
def test_minimal_digit_charts_have_one_valid_representation_per_input(r):
    k, s = r-5, r-6
    for radix in (digit_radices(s)[0], digit_radices(s)[-1]):
        case = coordinate_case(r, radix, (0,)*(k+1))
        assert all(len(group) == 1 for group in case['groups'])
        assert len(case['problem']['masks'])+4 <= 15


@pytest.mark.parametrize('r', [7, 8, 9, 10, 11])
def test_one_extra_digit_preserves_all_input_fibres_with_redundancy(r):
    k, s = r-5, r-6
    for radix in (digit_radices(s, 1)[0], digit_radices(s, 1)[-1]):
        case = coordinate_case(r, radix, tuple((3*j) % (1 << s) for j in range(k+1)))
        assert all(len(group) == 2 for group in case['groups'])
        assert len(case['problem']['masks'])+4 <= 16
        assert np.all(case['valid'][np.concatenate(case['groups'])])


def test_invalid_radix_or_shift_is_rejected():
    with pytest.raises(ValueError):
        coordinate_case(9, (1, 2, 0), (0,)*5)
    with pytest.raises(ValueError):
        coordinate_case(9, (1, 2, 4), (0,)*4)


def test_known_512_relation_is_a_registered_redundant_digit_control():
    from scripts.search_trace_radix_coordinate_cells import verify_trial
    import time
    case = coordinate_case(9, (7, 6, 4, 4), (5, 7, 4, 0, 0))
    assert tuple(sorted((7, 6, 4, 4))) in digit_radices(3, 1)
    assert all(len(group) == 2 for group in case['groups'])
    leaf = verify_trial(case, case['known_cell_q'], time.monotonic()+5)
    assert leaf['COPY_quality'] == (22, 2, 56, 82)
    assert leaf['verification']['unit_pairs'] == 256
