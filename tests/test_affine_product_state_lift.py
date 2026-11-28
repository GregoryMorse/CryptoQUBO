import numpy as np
import pytest

from scripts.probe_affine_product_state_lift import complement_coefficients,zero_interface_gauge
from scripts.polish_cached_modular_leaf import lifted_qubo_features
from scripts.polish_streaming_fixed_leaf import side_residues
from scripts.probe_balanced_prime_power_leaves import ternary_inverse_base_case
from scripts.verify_affine_streaming_leaf import verify_affine_leaf
from scripts.promote_streaming_leaf import verified_streaming_entry


@pytest.mark.parametrize('width',[2,3,5])
def test_every_boolean_gauge_preserves_the_whole_polynomial(width):
    words = np.arange(1 << width,dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width,dtype=np.uint64)) & 1).astype(np.int8)
    matrix = lifted_qubo_features(bits,width)
    q = tuple(range(1,matrix.shape[1]+1))
    original = matrix @ np.asarray(q)
    for mask in range(1 << width):
        gauged = complement_coefficients(q,width,mask)
        assert np.array_equal(matrix @ np.asarray(gauged),original[np.arange(1 << width) ^ mask])


def test_full_residue_affine_leaf_can_be_regauged_without_adding_bits():
    source = ternary_inverse_base_case(1)
    # Flip original left bit 0: offset becomes 2 and its weight becomes 1.
    affine = dict(source,left_basis=(1,1),left_offset=2,right_offset=0,
                  coefficients=complement_coefficients(source['coefficients'],4,1))
    verify_affine_leaf(affine)
    left,right,q,mask = zero_interface_gauge(3,affine['left_basis'],affine['right_basis'],2,0,affine['coefficients'])
    record = dict(affine,left_basis=left,right_basis=right,left_offset=0,right_offset=0,coefficients=q)
    assert sum(map(len,(left,right))) == 4
    assert verified_streaming_entry(record)[2]['covered_semantics'] == 2
    old = (side_residues(affine['left_basis'],3)+2) % 3
    assert np.array_equal(side_residues(left,3),old[np.arange(4) ^ (mask & 3)])


def test_unit_only_interface_is_not_silently_regauged():
    with pytest.raises(ValueError,match='unit-only'):
        zero_interface_gauge(3,(1,),(1,),1,1,(1,1,-2,0))
