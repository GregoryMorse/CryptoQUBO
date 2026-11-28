import pytest
from compiler.lazy_coefficient_polish import integer_caps_after_feasibility


def test_default_polishing_schedule_is_unchanged():
    assert integer_caps_after_feasibility(0,8)==[0]
    assert integer_caps_after_feasibility(10000,256)==[256,512,1024]
    assert integer_caps_after_feasibility(154,512)==[154]


def test_targeted_schedule_never_wastes_search_above_the_existing_frontier():
    assert integer_caps_after_feasibility(877,256,153)==[153]
    assert integer_caps_after_feasibility(20000,64,188)==[64,128,188]


def test_targets_do_not_override_the_verified_seed_or_accept_numerical_caps():
    assert integer_caps_after_feasibility(98,256,153)==[98]
    with pytest.raises(ValueError):integer_caps_after_feasibility(877,256,153.0)
