from scripts.certify_promoted_scalar_monotonicity import affine_system,profile
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_exact_phase_system_detects_nonaffine_restriction_and_returns_real_family():
    bad=affine_system((0,1,2,3),(0,0,0,1),2)
    assert bad['status']=='exact_affine_phase_contradiction'
    assert set(bad['row_support'])==set(range(4))
    good=affine_system((0,1,2,3),(0,1,1,0),2)
    assert good['status']=='necessary_affine_phase_family' and good['dimension']==0
    assert good['particular']==6


def test_known_single_majority_lift_is_not_excluded_by_necessary_test():
    base=audited_active_core(compile_shared_inverse_leaf(128));result=profile(base)
    assert not result['fixed_inherited_chart_one_new_half_digit_excluded']
    assert any(c['status']=='necessary_affine_phase_family' for c in result['cases'])
