import copy
import pytest
from compiler.zero_chart_dyadic_lift import recognize, verify_composition
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def unit4():
    p = dict(modulus=4, target=1, variables=1, auxiliary_bits=0,
        left_offset=1, right_offset=1, left_weights=[2], right_weights=[2], coefficients=[0, 0])
    p['verification'] = verify_shared_leaf(p)
    return p


def test_zero_cell_lift_is_full_cube_consistent_and_source_bound():
    parent = unit4(); report = recognize(parent, seconds=1)
    assert report['status'] == 'finite_cell_lift_composition_verified'
    child = report['candidate']
    assert child['variables'] == 2 and not child['lift_cells']
    assert verify_shared_leaf(child)['all_zero_words'] == child['verification']['all_zero_words']
    assert verify_composition(parent, child)['unit_pairs'] == 4
    changed = copy.deepcopy(child); changed['coefficients'][0] += 1
    with pytest.raises(ValueError, match='identity'):
        verify_composition(parent, changed)
    changed = copy.deepcopy(parent); changed['right_weights'][0] = 0
    with pytest.raises(ValueError, match='source'):
        verify_composition(changed, child)


def test_zero_chart_does_not_silently_accept_missing_or_changed_parent_witnesses():
    parent = unit4(); parent['verification']['all_zero_words'].pop()
    with pytest.raises(ValueError, match='complete parent zero chart'):
        recognize(parent, seconds=1)


def test_majority_containing_parent_lift_matches_full_native_cube():
    from tests.test_majority_cell_orientation import parent128
    parent = parent128(); report = recognize(parent, seconds=2)
    assert report['candidate'] is not None
    child = report['candidate']; audit = verify_shared_leaf(child)
    assert audit['all_zero_words'] == child['verification']['all_zero_words']
    assert audit['unit_pairs'] == 128
