from itertools import product

import pytest

from compiler.signed_projective_square import _attach_complement_sign, construct
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    metrics, shared_inverse_portfolio, verify_shared_leaf, verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit


def energy(q, bits):
    c,h,edges = _zero_auxiliary_terms(q,len(bits))
    return c+sum(a*b for a,b in zip(h,bits,strict=True))+sum(
        v*bits[i]*bits[j] for (i,j),v in edges.items())


@pytest.mark.parametrize('index',range(4))
def test_complement_sign_replays_both_quadratic_branches(index):
    q = _zero_auxiliary_vector(5,[2,0,-1],{(0,1):1,(0,2):-3,(1,2):2})
    signed = _attach_complement_sign(q,3,index)
    for x in product((0,1),repeat=3):
        for sign in (0,1):
            z = (*x[:index],sign,*x[index:])
            assert energy(signed,z)==energy(q,tuple(b^sign for b in x))


@pytest.fixture
def modulo_49():
    parent = dict(modulus=7,target=1,variables=3,auxiliary_bits=0,left_offset=6,
                  left_weights=(1,5,3),right_offset=6,right_weights=(1,3,5),
                  coefficients=_zero_auxiliary_vector(0,[1,0,0],{(0,1):-1,(0,2):-1,(1,2):1}))
    return construct(parent,0,(1,2),3,(4,1,2,4,2,1))


def test_signed_leaf_whole_cube_and_zero_field(modulo_49):
    q = modulo_49
    assert q['variables']==9 and q['auxiliary_bits']==0 and metrics(q)['maxh']==0
    replay = verify_shared_leaf_certificate(q)
    assert replay['unit_pairs']==42
    assert verify_shared_leaf(q)['all_zero_words']==replay['all_zero_words']
    audit = component_cube_audit(q['coefficients'],q['variables'],3)
    assert audit['assignments']==512
    assert audit['minimum_invalid_energy']==1
    assert audit['all_zero_words']==replay['all_zero_words']


def test_signed_leaf_rejects_changed_decoder_direction_and_gauge(modulo_49):
    leaf = modulo_49
    with pytest.raises(ValueError,match='changed signed projective field'):
        verify_shared_leaf_certificate(dict(leaf,right_offset=(leaf['right_offset']+1)%49))
    proof = leaf['prime_square_parent']
    with pytest.raises(ValueError,match='projective identity'):
        verify_shared_leaf_certificate(dict(leaf,prime_square_parent=dict(proof,projective_row=[0]*6)))
    with pytest.raises(ValueError,match='exact zero word'):
        verify_shared_leaf_certificate(dict(leaf,prime_square_parent=dict(proof,gauge_word=-1)))


def test_non_coordinate_section_has_exact_841_relation():
    choices = shared_inverse_portfolio(include_adapter_variants=True)[841]
    leaf = next(v for v in choices.values() if v.get('prime_square_parent',{}).get('version')==7)
    proof = verify_shared_leaf_certificate(leaf)
    assert proof['unit_pairs']==812 and leaf['variables']<=40 and metrics(leaf)['maxh']==0
    data = leaf['prime_square_parent']
    changed = list(data['root_coefficients'])
    changed[-1] += 1
    with pytest.raises(ValueError,match='recorded exact zero set'):
        verify_shared_leaf_certificate(dict(leaf,prime_square_parent=dict(data,root_coefficients=changed)))
