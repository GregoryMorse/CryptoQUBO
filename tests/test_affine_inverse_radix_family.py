import copy
import numpy as np
import pytest
from compiler.affine_inverse_radix_family import census,identity_coefficients,inverse_weights,orbit_key,lift_template
from compiler.affine_inverse_radix_family import normalized_affine_inverse_possible,saturated_affine_inverse_obstruction
from itertools import product
from scripts.synthesize_joint_cyclic_inverse_cell import problem


def test_complete_base64_affine_identity_census_has512_bases_and40_NOT_unit_classes():
    data=census(64)
    assert data['raw_valuation_bases_checked']==1024 and data['affine_inverse_bases']==512
    assert len(data['NOT_unit_classes'])==40
    members=[tuple(w)for c in data['NOT_unit_classes']for w in c['members']]
    assert len(set(members))==512
    B=(np.arange(32)[:,None]>>np.arange(5))&1
    for c in data['NOT_unit_classes']:
        R=c['right_weights'];L=c['left_weights']
        assert np.all((1+B@R)*(1+B@L)%64==1)
        assert all(orbit_key(w,64)==tuple(R)for w in c['members'])
    assert orbit_key((2,4,8,16,32),64)!=orbit_key(inverse_weights((2,4,8,16,32),64),64)


@pytest.mark.parametrize('modulus,digits,active,groups',[(512,3,5,32),(1024,5,6,64)])
def test_lift_templates_have_exact_unit_bijection_and_low_inverse_prefix_but_no_QUBO_claim(modulus,digits,active,groups):
    data=census(64)
    for index in(0,6,22,39):
        chart=lift_template(modulus,data['NOT_unit_classes'][index]['right_weights'])
        p=problem(chart,digits)
        assert p['input_variables']==active
        assert p['old_fixed_decoder_quotient_proof']['reduced_unit_groups']==groups
        assert chart['arithmetic_template_only_NOT_a_QUBO_formula'] and 'coefficients'not in chart


def test_bad_low_affine_inverse_identity_is_rejected_before_synthesis():
    with pytest.raises(ValueError,match='affine inverse identity'):lift_template(512,[6,4,8,16,32])
    with pytest.raises(ValueError,match='valuation'):lift_template(512,[2,4,8,32,16])


def test_closed_form_affine_inverse_condition_matches_every_small_valuation_basis():
    for m in(8,16,32,64):
        for R in product(*[range(1<<v,m,1<<(v+1))for v in range(1,m.bit_length()-1)]):
            _,single,pairs=identity_coefficients(R,m)
            assert normalized_affine_inverse_possible(R,m)==(not any(single)and not any(pairs))


def test_mod128_pair_obstruction_has_incompatible_residue_requirements():
    for b,c,d in product(range(2,128,4),range(4,128,8),range(8,128,16)):
        first=b*c*(2+b+c)%128==0;second=b*d*(2+b+d)%128==0
        if first:assert b%8==2
        if second:assert b%8==6
        assert not(first and second)
    for r in(7,10,128,4096):
        p=saturated_affine_inverse_obstruction(r)
        assert p['shared_affine_decoder_variables_at_least']==r
        assert p['more_than_one_extra_bit_or_superlinear_growth_NOT_proved']
