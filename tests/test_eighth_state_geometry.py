import numpy as np
import pytest

from scripts.eighth_state_geometry import eighth_code_fibers,eighth_radix_grammar,EIGHTH_AXES
from scripts.search_counted_half_state_merges import contracted_case,complete_arithmetic_fibers,restore_shared
from scripts.search_routed_copy_inverse_leaf import rows


@pytest.fixture(scope='module')
def base():return contracted_case()


PATTERNS=sorted({digits for digits,phase in eighth_radix_grammar() if phase==0},key=lambda d:(len(d),d))


def test_grammar_is_targeted_and_complement_phases_are_accounted_for():
    assert len(PATTERNS)==15
    assert len(list(eighth_radix_grammar()))==60
    assert len(list(eighth_radix_grammar(all_complement_phases=True)))==120
    assert all(4 in d and {1,2,4}<=set(d) for d in PATTERNS)


@pytest.mark.parametrize('digits',PATTERNS)
def test_eighth_state_replacements_have_complete_honest_fibers_and_counted_ports(base,digits):
    case,local=eighth_code_fibers(base,digits)
    groups=complete_arithmetic_fibers(case);pool=tuple(w for group in groups for w in group)
    assert case['width']==12+len(digits)
    assert case['merged_axes']==EIGHTH_AXES
    assert len(case['selected'])==256 and len(groups)==256
    assert len(pool)==512*(1 << (len(digits)-3))
    assert set(w for group in local for w in group).issubset(pool)
    assert not np.any(rows(case,pool)[2])
    assert all(a or b for a,b in zip(case['left_weights'],case['right_weights']))
    skeleton=restore_shared(case,(0,)*(case['width']*(case['width']+1)//2+1))
    assert 'verification' not in skeleton  # Zero coefficients are NEVER a certificate.
    assert skeleton['eighth_output_digits']==digits and skeleton['state_group_order']==8
    assert 2+sum(bool(w) for w in skeleton['left_weights'])+sum(bool(w) for w in skeleton['right_weights'])==28+len(digits)


@pytest.mark.parametrize('phase',range(4))
def test_phase_plus_four_is_an_exact_boolean_gauge_not_a_new_feasibility_case(base,phase):
    digits=(1,2,3,4)
    a,_=eighth_code_fibers(base,digits,affine_phase=phase)
    b,_=eighth_code_fibers(base,digits,affine_phase=phase+4)
    mask=1 << (len(a['kept_axes'])+digits.index(4))
    ga=complete_arithmetic_fibers(a);gb=complete_arithmetic_fibers(b)
    assert all({w^mask for w in x}==set(y) for x,y in zip(ga,gb))
    for word in np.random.default_rng(447).integers(0,1 << a['width'],128):
        word=int(word)
        for side in ('left','right'):
            va=(a[side+'_offset']+sum(v*(word >> i & 1) for i,v in enumerate(a[side+'_weights']))) % 4096
            vb=(b[side+'_offset']+sum(v*((word^mask) >> i & 1) for i,v in enumerate(b[side+'_weights']))) % 4096
            assert va==vb


def test_invalid_or_noncovering_digit_proposals_are_rejected(base):
    for digits,phase in (((1,1,1),0),((1,2,4),8),((4,2,1),0),((1,2,4,0),0)):
        with pytest.raises(ValueError):eighth_code_fibers(base,digits,affine_phase=phase)
