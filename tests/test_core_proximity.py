import numpy as np
import pytest
from scripts.recover_verified_core_proximity import proximity_box,proximity_center,dual_slack_budget


def test_proximity_box_caps_actual_shifted_COPY_coefficients():
    lower,upper=proximity_box((4.2,-3.2,.5),(1,0,1),5,2)
    assert list(lower)==[2,-5,-2] and list(upper)==[4,-1,3]
    assert np.all(lower+np.array((1,0,1))>=-5)
    assert np.all(upper+np.array((1,0,1))<=5)
    with pytest.raises(ValueError,match='empty'):
        proximity_box((20.,),(1,),5,1)


def test_verified_integer_point_can_seed_the_next_strict_cap_neighborhood():
    center=dict(status='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay',best_core_coefficients=(1,1,-2,0))
    assert proximity_center(center)==((1,1,-2,0),'integer_incumbent_heuristic')
    center['best_core_coefficients']=(1.,1,-2,0)
    with pytest.raises(ValueError):proximity_center(center)


def test_exact_dual_budget_forces_the_optimal_face_and_bounds_integer_slacks():
    certificate=dict(weighted_coefficient_l1=2,shifted_rhs=20,inequality_word_weights=((3,2),(7,1)))
    assert dual_slack_budget(certificate,10)==(0,((3,0),(7,0)))
    assert dual_slack_budget(certificate,11)==(2,((3,1),(7,2)))
    with pytest.raises(ValueError,match='already excluded'):dual_slack_budget(certificate,9)
