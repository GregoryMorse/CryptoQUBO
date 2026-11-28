import pytest
from scripts.admit_witness_orbit_gains import require_current_zero_section
from scripts.admit_real_coordinate_gains import audit


def point():
    return dict(modulus=3,target=1,variables=2,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1],right_weights=[1,1],coefficients=[0,-1,0,1],
        mapped_source_zero_words=[1,3],separator_required_zero_words_before_final_complement=[2,3])


def test_new_ANY_section_need_not_preserve_the_ancestral_zero_words():
    p=point();vector,scalar=audit(p)
    assert vector['all_zero_words']==[2,3]and 1 not in scalar['all_zero_words']
    assert require_current_zero_section(p)['ancestral_zero_section_required']is False


def test_current_zero_section_is_still_exactly_audited():
    p=point();p['separator_required_zero_words_before_final_complement']=[1,3]
    with pytest.raises(ValueError):require_current_zero_section(p)
