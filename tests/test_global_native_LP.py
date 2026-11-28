import pytest
from scripts.separate_global_native_LP import replay_witness


def test_exact_fractional_counterexample_is_not_rounded_to_integer_energy():
    P=(1,1,0,-2,0,0,0);Q=(1,1,1,-2,0,0,0)
    r=replay_witness(P,Q,2,1,3)
    assert r['parent_energy']==1 and r['energy_numerator']==1 and r['denominator']==2


def test_global_row_rejects_parent_zero_and_nonviolating_energy():
    P=(1,1,0,-2,0,0,0);Q=(1,1,1,-2,0,0,0)
    with pytest.raises(ValueError):replay_witness(P,Q,1,1,3)
    with pytest.raises(ValueError):replay_witness(P,Q,2,0,3)
    with pytest.raises(ValueError):replay_witness(P,tuple(float(v)for v in Q),2,1,3)


def test_single_word_excludes_even_real_scalar_repairs_at_cap128():
    from scripts.audit_small_parent_repair_floor import derive
    r=derive((2,22,0,0),(-7,54,0,0),1,2)
    assert r['real_multiplier_necessary_lower_bound']==[7,2]
    assert r['nonconstant_maxQ_necessary_lower_bound_real']==[131,1]
    assert r['nonconstant_maxQ_necessary_lower_bound_integer']==142
    assert r['status']=='fixed_scalar_repair_family_excluded_at_coefficient_cap'
    assert derive((2,22,0,0),(-7,54,0,0),1,2,200)['status']=='coefficient_floor_only_NOT_exclusion'


def test_exact_finite_parent_start_does_not_claim_global_or_exceed_cap():
    import numpy as np
    from scripts.separate_global_native_LP import finite_parent_start
    P=(2,22,0,0);N=(-7,54,0,0);F=np.array([[1,0,0,1],[0,1,0,1]])
    r=finite_parent_start(P,N,1,F,200)
    assert r['parent_multiplier_numerator']==4
    assert r['numerator_coefficients']==[1,142,0,0]
    assert r['global_feasibility_NOT_claimed']
    assert finite_parent_start(P,N,1,F,128)is None


def test_global_counterexample_record_keeps_one_exact_denominator():
    from scripts.separate_global_native_LP import global_record
    r=global_record(dict(word=1,denominator=2,energy_numerator=1),3,[1,1,1,-2,0,0,0],2)
    assert r['denominator']==2 and r['iteration']==3 and r['numerator_coefficients'][0]==1
    with pytest.raises(ValueError):global_record(dict(word=1,denominator=3),3,[1]*7,2)


def test_independent_global_cut_replay_preserves_history_and_distance():
    from copy import deepcopy
    from scripts.audit_global_native_LP import verify
    Q=[1,1,1,-1,-1,-1,0];P=[1,1,1,0,0,0,0]
    active=[1,2,3,4,5,6]
    d=dict(invalid_words=[*active,7],inherited_invalid_words=active,
           global_counterexamples=[dict(iteration=0,numerator_coefficients=Q,denominator=1,word=7,parent_energy=3,energy_numerator=0)],
           retained_radius_two_counterexamples=[],numerator_coefficients=Q,denominator=1,
           point_invalid_words=active,last_point_has_pending_cuts=True)
    r=verify(d,[0],P,3)
    assert r['global_witnesses']==1 and r['global_minimum_Hamming_distances']==[3]
    bad=deepcopy(d);bad['global_counterexamples'][0]['energy_numerator']=1
    with pytest.raises(ValueError):verify(bad,[0],P,3)
    bad=deepcopy(d);bad['invalid_words']=active
    with pytest.raises(ValueError):verify(bad,[0],P,3)


def test_parent_adjustment_units_cover_all_retained_neighborhood_gaps():
    from scripts.prepare_global_refined_rounding_target import required_parent_units
    assert required_parent_units([-7,2,4],[2,0,1],2)==5
    assert required_parent_units([2,3],[0,1],2)==0
    with pytest.raises(ValueError):required_parent_units([0],[0],1)
