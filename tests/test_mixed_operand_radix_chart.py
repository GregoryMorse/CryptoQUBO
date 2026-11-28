from math import gcd
import pytest
from compiler.mixed_operand_radix_chart import bounded_radix,construct
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart


@pytest.mark.parametrize('modulus',[5,11,23,43,49])
def test_mixed_coordinates_cover_every_unit_pair_with_affine_offsets(modulus):
    p=construct(modulus,(1,1),(1,-1),offset=(2,3))
    c=canonical_medium_chart(p)
    assert len(c['mapped_source_zero_words'])==sum(gcd(a,modulus)==1 for a in range(modulus))
    assert p['separator_constructed']is False
    assert sum(bounded_radix(modulus))==modulus-1


def test_singular_mixing_or_incomplete_radix_is_rejected():
    with pytest.raises(ValueError):construct(23,(1,1),(2,2))
    with pytest.raises(ValueError):construct(23,(1,0),(0,1),radices=[[1],[1,2,4,8,16]])


def test_constructor_never_claims_that_the_inverse_witnesses_form_a_QUBO():
    p=construct(23,(1,2),(2,1))
    assert p['proposed_variables']==10 and'coefficients'not in p


def test_extra_shared_radix_bit_gives_two_representatives_not_a_hidden_auxiliary():
    p=construct(23,(1,0),(0,1),extra_column=(1,-1))
    c=canonical_medium_chart(p)
    assert c['variables']==11 and c['auxiliary_bits']==0
    assert len(c['mapped_source_zero_words'])==44
    assert all(a or b for a,b in zip(c['left_weights'],c['right_weights']))
    with pytest.raises(ValueError):construct(23,(1,0),(0,1),extra_column=(0,0))
