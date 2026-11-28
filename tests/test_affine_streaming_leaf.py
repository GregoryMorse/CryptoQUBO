import numpy as np
import pytest

from scripts.verify_affine_streaming_leaf import verify_affine_leaf
from scripts.search_lifted_square_energy_descent import state_table,verified_leaf_candidate
from scripts.probe_balanced_prime_power_leaves import balanced_interval_extension
from scripts.promote_streaming_leaf import verified_streaming_entry
from sat_qubo.modular_qubo import AffineModularMultiplicationProblem,verify_affine_modular_multiplication_qubo


def affine_control():
    # Both affine decoders are 1+b (mod 3); xy=1 iff their bits agree.
    return dict(status='sat',mode='product',modulus=3,target=1,
        left_offset=1,right_offset=1,left_basis=[1],right_basis=[1],
        auxiliary_bits=0,coefficients=[1,1,-2,0])


def test_square_certificate_lane_rejects_offsets_instead_of_dropping_them():
    with pytest.raises(ValueError,match='affine square offsets'):
        verified_leaf_candidate(3,(1,),(1,),(1,1,-2,0),0,'control',left_offset=1)


def test_affine_audit_preserves_offsets_and_matches_independent_oracle():
    c = affine_control()
    audit = verify_affine_leaf(c)
    problem = AffineModularMultiplicationProblem(3,1,1,(1,),1,(1,))
    assert verify_affine_modular_multiplication_qubo(problem,c['coefficients'],tolerance=0)[0]
    assert audit['covered_semantics'] == 2 and audit['zero_states'] == 2
    with pytest.raises(ValueError,match='offsets'):
        verified_streaming_entry(c)
    with pytest.raises(ValueError):
        verify_affine_leaf(dict(c,left_offset=0,right_offset=0))
    with pytest.raises(ValueError,match='exact integer'):
        verify_affine_leaf(dict(c,coefficients=[1.5,1,-2,0]))


@pytest.mark.parametrize('p',[19,23,25,29,31])
def test_centered_interval_groups_use_affine_decoders_and_negation(p):
    basis = balanced_interval_extension(3,2,p)
    offset = ((27-p)//2) % p
    bits,matrix,margins,groups = state_table(p,basis,basis,0,'product',1,
        left_offset=offset,right_offset=offset)
    left = (offset+bits[:,:6] @ np.asarray(basis)) % p
    right = (offset+bits[:,6:] @ np.asarray(basis)) % p
    assert np.array_equal(margins,(left*right % p != 1).astype(np.int8))
    assert np.array_equal(left,(-left[::-1]) % p)
    assert np.array_equal(right,(-right[::-1]) % p)
    assert len(groups) == sum(np.gcd(x,p) == 1 for x in range(p))
