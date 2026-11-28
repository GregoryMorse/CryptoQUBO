import numpy as np
import pytest

from scripts.probe_partial_square_affine_lift import (
    lift_affine_coefficients,fold_affine_coefficients,recover_lifted_partial_square_separator,
    isolate_single_missing_fiber)
from scripts.polish_cached_modular_leaf import lifted_qubo_features
from scripts.promote_streaming_leaf import verified_streaming_entry


def test_affine_state_lift_uses_original_auxiliary_cache_order_and_exactly_repairs_zero():
    coefficients = lift_affine_coefficients((1,1,-3,1),2,(1,1,-1))
    assert coefficients == (1,1,-3,1,1,-1,1)
    record = dict(status='sat',mode='square',modulus=2,target=-1,
                  left_basis=[1],right_basis=[1],auxiliary_bits=1,coefficients=coefficients)
    _,_,audit = verified_streaming_entry(record,allow_small_auxiliary=True)
    assert audit['covered_semantics'] == 2
    assert audit['minimum_invalid_energy'] >= 1


def test_affine_lift_rejects_incompatible_coefficient_shapes():
    with pytest.raises(ValueError,match='counts'):
        lift_affine_coefficients((1,1,-3,1),2,np.zeros(4))


@pytest.mark.parametrize('original,old_auxiliary',[(3,1),(2,2)])
def test_second_and_third_state_fold_preserve_polynomial_energy_and_auxiliary_order(original,old_auxiliary):
    base = tuple(range(-5,6))
    affine = (7,-3,2,4,-6)
    combined = lift_affine_coefficients(base,original,affine,old_auxiliary)
    words = np.arange(32,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(5,dtype=np.uint64)) & 1).astype(np.int8)
    before = lifted_qubo_features(bits[:,:4],original) @ np.asarray(base)
    after = lifted_qubo_features(bits,original) @ np.asarray(combined)
    correction = (bits[:,:4] @ np.asarray(affine[:-1])+affine[-1])*bits[:,4]
    np.testing.assert_array_equal(after,before+correction)
    folded = fold_affine_coefficients(base,original,affine,old_auxiliary)
    np.testing.assert_array_equal(lifted_qubo_features(bits[16:,:4],original) @ folded,after[16:])


def test_lifted_partial_recovery_checks_entire_cube_not_snapshot_metadata():
    point = dict(original_variables=2,auxiliary_bits=1,
                 continuous_coefficients=[1,1,-2,0,0,1,1],
                 selected_words=[0,3],fiber_minima=[1,1])
    bits,matrix,margins,groups,coefficients,energy = recover_lifted_partial_square_separator(
        2,(1,),(1,),point)
    assert len(bits) == 8 and len(groups) == 2
    assert min(energy) == 1
    assert np.all(energy >= margins)
    invalid = dict(point,continuous_coefficients=[0]*7)
    with pytest.raises(ValueError,match='no small exact'):
        recover_lifted_partial_square_separator(2,(1,),(1,),invalid)


@pytest.mark.parametrize('old_auxiliary',[0,1,2])
def test_single_missing_isolation_is_exact_with_existing_state_ports(old_auxiliary):
    from scripts.search_lifted_square_energy_descent import state_table
    from scripts.probe_partial_square_lp_recovery import partial_integer_point
    bits,matrix,margins,groups = state_table(2,[1],[1],old_auxiliary)
    # E=x+y+sum(existing states) has exactly one covered semantic fiber.
    base = [0]*matrix.shape[1]
    base[0] = base[1] = 1
    auxiliary_start = 3+2*old_auxiliary
    base[auxiliary_start:auxiliary_start+old_auxiliary] = [1]*old_auxiliary
    partial_integer_point(matrix,margins,groups,base,old_auxiliary)
    energy = matrix @ np.asarray(base,dtype=np.int64)
    certificate,point,isolation = isolate_single_missing_fiber(
        2,[1],[1],bits,groups,base,energy,old_auxiliary)
    assert certificate['auxiliary_bits'] == old_auxiliary+1
    assert certificate['verification']['covered_semantics'] == 2
    assert certificate['verification']['minimum_invalid_energy'] == 1
    assert point['approximately_zero_fibers'] == 2 and isolation['energy'] == 2
    with pytest.raises(ValueError,match='one missing'):
        isolate_single_missing_fiber(2,[1],[1],bits,groups,base,energy*0,old_auxiliary)
