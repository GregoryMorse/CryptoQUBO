import copy
import pytest
from tests.test_majority_cell_orientation import parent128
from compiler.free_high_orbit_proof import verify
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def test_core_and_orbit_proof_matches_independent_complete_native_cube():
    point = parent128(); point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=[3, 4, 5])
    proof = verify(point); native = verify_shared_leaf(point)
    assert proof['all_zero_words'] == native['all_zero_words']
    assert proof['unit_pairs'] == 64
    assert proof['core_assignments_enumerated'] == 16
    assert proof['native_assignments_proved_nonnegative'] == 128
    assert proof['invalid_semantic_gap'] == native['invalid_semantic_gap']


def test_nonfree_energy_axis_and_incomplete_orbit_are_rejected():
    point = parent128(); point['free_high_orbit'] = dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=[0, 4, 5])
    with pytest.raises(ValueError, match='affects the energy'):
        verify(point)
    point['free_high_orbit']['free_axes'] = [3, 4, 5]
    point['right_weights'][3] = 0; point['left_weights'][3] = 0
    with pytest.raises(ValueError, match='complete high-unit orbit'):
        verify(point)


def test_affine_unit64_with_no_invalid_native_assignments_has_nullable_gap():
    point = dict(modulus=64, target=1, variables=5, auxiliary_bits=0,
        left_offset=1, right_offset=1, left_weights=[42, 12, 56, 48, 32],
        right_weights=[2, 4, 8, 16, 32], coefficients=[0] * 16,
        free_high_orbit=dict(format='cryptoqubo.free-high-binary-orbit.v1', free_axes=[2, 3, 4]))
    proof = verify(point)
    assert proof['unit_pairs'] == 32 and proof['invalid_semantic_gap'] is None
