from fractions import Fraction
import pytest
from scripts.probe_positive_zero_face_pivot import fiber_aliases,first_crossing,integer_line_point,right_prefix_axes
from scripts.verify_scalar_zero_face_exclusion import positive_on_open_interval


def test_complete_left_aliases_fix_right_bits_and_preserve_actual_residues():
    case=dict(width=3,modulus=4,left_offset=1,right_offset=1,left_weights=(2,2,0),right_weights=(0,0,2))
    words,y=fiber_aliases(case,0)
    assert list(map(int,words))==[0,3] and y==1
    words,y=fiber_aliases(case,4)
    assert list(map(int,words))==[5,6] and y==3


def test_first_crossing_uses_exact_ratios_and_only_negative_directions():
    assert first_crossing([3,2,9],[-6,-4,2],[7,3,1])==(Fraction(1,2),3,2)
    assert first_crossing([2],[1],[0])==(None,None,0)
    with pytest.raises(ValueError):first_crossing([-1],[-2],[0])
    assert integer_line_point([2,4],[0,-2],Fraction(1,2))==(2,3)


def test_right_prefix_injectivity_is_checked_not_assumed_from_a_radix():
    case=dict(width=2,modulus=64,left_offset=1,right_offset=1,left_weights=(2,4),right_weights=(2,4))
    assert right_prefix_axes(case)==(0,1)
    with pytest.raises(ValueError):right_prefix_axes(dict(case,right_weights=(2,2)))


def test_open_interval_positivity_does_not_accept_a_stationary_old_zero():
    assert positive_on_open_interval(0,16,Fraction(7,8))
    assert positive_on_open_interval(18,-16,Fraction(7,8))
    assert not positive_on_open_interval(0,0,Fraction(7,8))
    assert not positive_on_open_interval(14,-16,Fraction(7,8))
