import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.synthesize_semantic_group_scalar_lift import solve
from scripts.compile_conditional_promoted_carry import promoted_port_accounting,compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from tests.test_conditional_promoted_carry import known_record


@pytest.mark.parametrize('normalized',(False,True))
def test_native_grouped_zero_inequalities_and_actual_unit_coverage_positive_control(normalized):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=solve(compile_shared_inverse_leaf(128),seconds=10,normalized=normalized)
    assert result['status']=='verified_semantic_group_scalar_lift'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['disjoint_leaf']['existing_variables']==18


def test_exact_port_cost_charges_each_activated_old_decoder_port():
    base=dict(width=3,modulus=128,left_weights=(0,2,0),right_weights=(4,0,8))
    cost=promoted_port_accounting(base,(0,1,0,1,0),2)
    assert cost['parent_disjoint_ports']==11
    assert cost['activated_old_left_ports']==(0,2)
    assert cost['increment']==6 and cost['child_disjoint_ports']==17
    assert cost['six_per_exponent_step_budget_met']
    assert promoted_port_accounting(base,(0,1,0,1,0),3)['increment']==7
    with pytest.raises(ValueError):promoted_port_accounting(base,(0,1,2,0,0),2)


def test_counted_port_formula_matches_literal_compilation_and_phase_is_audited():
    record=known_record();original=compile_record(record,exact_local_minimum=True)
    record['affine_phase']=original['phase']
    result=compile_record(record,exact_local_minimum=True)
    assert result['port_accounting']['child_disjoint_ports']==result['disjoint_leaf']['existing_variables']
    assert result['disjoint_leaf']==original['disjoint_leaf']
    record['affine_phase']=list(original['phase']);record['affine_phase'][0]^=1
    with pytest.raises(ValueError,match='phase failed exact replay'):compile_record(record)


@pytest.mark.parametrize('retain_all_parent_zeros',(False,True))
def test_grouped_pair_model_positive_control_with_six_port_step_budget(retain_all_parent_zeros):
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=solve(compile_shared_inverse_leaf(128),seconds=10,outputs=2,max_port_increment=6,
        retain_all_parent_zeros=retain_all_parent_zeros)
    assert result['status']=='verified_semantic_group_relation_lift'
    assert result['compiled']['all_high_orbit_unit_pairs']==128
    assert result['compiled']['port_accounting']['increment']<=6
    if retain_all_parent_zeros:
        assert len(result['required_zero_patterns'])==result['parent_care_rows']
        assert result['compiled']['all_local_zero_codes_composed']>=result['parent_care_rows']
