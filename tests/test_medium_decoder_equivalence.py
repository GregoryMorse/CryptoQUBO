import pytest
from compiler.affine_decoder_equivalence import (canonical_decoder_geometry,canonical_medium_decoder_geometry,
    canonical_medium_decoder_witness,apply_decoder_transform,medium_decoder_geometry_key)


def source():
    return dict(modulus=8,target=1,variables=16,left_offset=1,right_offset=1,
                left_weights=[1,2,4,1]*4,right_weights=[3,4,4,1]*4)


def test_new_medium_profile_does_not_change_the_old_guard():
    p=source()
    with pytest.raises(ValueError):canonical_decoder_geometry(p)
    assert canonical_medium_decoder_geometry(p)[:3]==(8,16,1)


def test_medium_canonical_witness_is_an_exact_decoder_transform():
    p=source();w=canonical_medium_decoder_witness(p)
    assert apply_decoder_transform(p,w)==w['canonical_geometry']


def test_unit_NOT_permutation_and_port_swap_equivalence_is_preserved():
    p=source();w=dict(unit=3,swap=True,complement_mask=35,new_to_old=list(reversed(range(16))))
    m,n,target,(lo,ro,cols)=apply_decoder_transform(p,w)
    q=dict(modulus=m,variables=n,target=target,left_offset=lo,right_offset=ro,
           left_weights=[c[0]for c in cols],right_weights=[c[1]for c in cols])
    assert medium_decoder_geometry_key(p)==medium_decoder_geometry_key(q)


def test_medium_profile_keeps_a_finite_variable_guard():
    p=source();p['variables']=18;p['left_weights'] +=[1,1];p['right_weights'] +=[1,1]
    with pytest.raises(ValueError):canonical_medium_decoder_geometry(p)
