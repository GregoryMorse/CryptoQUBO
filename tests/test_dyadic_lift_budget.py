from fractions import Fraction
import pytest
from compiler.dyadic_lift_budget import counted_lift_prefix,periodic_six_port_contract,check_potential_step


def test_actual_latest_lineage_costs_do_not_silently_assume_six_ports():
    points=counted_lift_prefix(13,39,[6,8])
    assert [p['variables']for p in points]==[39,47,57]
    assert [p['six_r_minus_variables']for p in points]==[39,37,33]


def test_amortized_cycle_allows_expensive_steps_but_counts_prefix_overshoot():
    contract=periodic_six_port_contract(13,39,[6,2])
    assert contract['average_ports_per_bit']==Fraction(6)
    assert contract['conditional_C']==37
    assert not contract['transition_cycle_repeatability_proved']
    for point in counted_lift_prefix(13,39,[6,2]*100):
        assert point['variables']<=6*point['bits']-contract['conditional_C']


def test_no_linear_compiler_is_inferred_from_a_finite_good_fit():
    bad=periodic_six_port_contract(13,39,[6,8])
    assert not bad['six_port_cost_bound_if_cycle_repeats']and bad['conditional_C']is None
    good=periodic_six_port_contract(10,26,[4])
    assert good['conditional_C']==34 and not good['actual_cell_existence_proved']
    assert not good['assembled_coefficient_or_sparsity_bound_proved']


def test_potential_telescopes_and_bad_counts_are_rejected():
    assert check_potential_step(6,6,4)and check_potential_step(8,4,0)
    assert not check_potential_step(8,0,0)
    with pytest.raises(ValueError):counted_lift_prefix(13,39,[1.5])
    with pytest.raises(ValueError):periodic_six_port_contract(13,39,[])
