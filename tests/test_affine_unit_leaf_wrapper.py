import numpy as np
import pytest

from scripts.wrap_affine_unit_leaf import (
    exact_sparse_affine_audit,compile_wrapped_affine_leaf,wrapped_coefficients,restriction_vectors)
from scripts.polish_streaming_fixed_leaf import features
from scripts.promote_streaming_leaf import verified_streaming_entry
from sat_qubo.modular_qubo import direct_power_of_two_wrapped_affine_unit_product_qubo


def source():
    # x=1+u, y=1+v mod3. Equality of u,v is exact inversion here.
    return dict(mode='product',modulus=3,target=1,left_offset=1,right_offset=1,
                left_basis=[1],right_basis=[1],auxiliary_bits=0,coefficients=[1,1,-2,0])


def test_wrapper_has_exact_identity_for_every_added_port_and_original_word():
    old=source();q=wrapped_coefficients(old)
    for (a,b),polynomial in restriction_vectors(q,1,2).items():
        assert polynomial==tuple(old['coefficients'][:-1]+[1-a*b])
    _,small=features(np.arange(4),2)
    _,large=features(np.arange(16),4)
    expected=[]
    for word in range(16):
        a,b=word & 1,(word >> 2) & 1
        old_word=((word >> 1) & 1) | (((word >> 3) & 1) << 1)
        expected.append(int(small[old_word] @ np.asarray(old['coefficients']))+1-a*b)
    assert np.array_equal(large @ np.asarray(q),expected)


def test_compositional_proof_matches_an_independent_full_larger_cube_audit():
    record=compile_wrapped_affine_leaf(source(),independent_source_oracle=True)
    _key,_entry,audit=verified_streaming_entry(record)
    proof=record['verification']
    assert proof['covered_semantics']==audit['covered_semantics']==2
    assert proof['all_zero_words']==audit['all_zero_words']
    assert proof['minimum_invalid_energy']==audit['minimum_invalid_energy']==1
    assert record['existing_variables']==4 and record['auxiliary_bits']==0
    assert record['max_abs_coefficient']==2
    assert proof['source_cube_audit']['independent_existing_oracle_agrees']


def test_sparse_audit_does_not_trust_a_forged_sat_or_partial_relation():
    record=source();record.update(status='sat',coefficients=[0,0,0,0])
    with pytest.raises(ValueError,match='integer energy audit'):
        exact_sparse_affine_audit(record)
    record=source();record['coefficients']=[1,1,-1,0]
    with pytest.raises(ValueError,match='semantic zero coverage'):
        exact_sparse_affine_audit(record)


def test_offsets_and_exact_integer_domain_are_never_silently_discarded():
    with pytest.raises(ValueError,match='exact aux-free'):
        exact_sparse_affine_audit(dict(source(),left_offset=1.5))
    with pytest.raises(ValueError,match='exact aux-free'):
        exact_sparse_affine_audit(dict(source(),coefficients=[1,1,-2.5,0]))
    with pytest.raises(ValueError,match='exact aux-free'):
        exact_sparse_affine_audit(source(),maximum_width=26)


@pytest.mark.parametrize('exponent',[8,9,10])
def test_public_finite_compiler_matches_independent_polynomial_transcription(exponent):
    from scripts.generate_affine_dyadic_cache import payload
    source=payload(exponent,exponent,maxq2=True)['entries'][0]
    problem,encoding=direct_power_of_two_wrapped_affine_unit_product_qubo(exponent)
    assert encoding.coefficients==wrapped_coefficients(source)
    assert problem.left_basis==(source['left_offset'],*source['left_basis'])
    assert problem.right_basis==(source['right_offset'],*source['right_basis'])
    assert encoding.nsubs==0 and problem.n==4*exponent-14
    assert max(map(abs,encoding.coefficients[:-1]))==2
    assert len(encoding.zero_witnesses)==1 << (exponent-1)


def test_finite_compiler_does_not_claim_a_uniform_linear_family():
    with pytest.raises(ValueError,match='finite verified'):
        direct_power_of_two_wrapped_affine_unit_product_qubo(11)
