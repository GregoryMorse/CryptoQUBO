import numpy as np
import pytest

from scripts.search_lifted_square_energy_descent import state_table
from scripts.probe_lifted_square_lp_recovery import audit_complete_real_chart


def test_complete_real_point_is_audited_without_becoming_integer_certificate():
    _bits,matrix,margins,groups = state_table(2,[1],[1],1)
    # Nonintegral but with invalid gap one; no integer claim is made.
    point = dict(continuous_coefficients=[1.25,1.25,-2.5,0,0,0,0],selected_words=[0,3])
    values,selected,_energy = audit_complete_real_chart(matrix,margins,groups,point)
    assert selected == (0,3) and values[0] == 1.25


@pytest.mark.parametrize('change',[
    dict(selected_words=[0,0]),
    dict(selected_words=[0,3.5]),
    dict(continuous_coefficients=[0.5,0.5,-1,0,0,0,0]),
    dict(continuous_coefficients=[1,1,-2,0,0,0,1]),
])
def test_wrong_fiber_small_gap_and_partial_points_do_not_pass(change):
    _bits,matrix,margins,groups = state_table(2,[1],[1],1)
    point = dict(continuous_coefficients=[1,1,-2,0,0,0,0],selected_words=[0,3])
    point.update(change)
    with pytest.raises(ValueError):
        audit_complete_real_chart(matrix,margins,groups,point)
