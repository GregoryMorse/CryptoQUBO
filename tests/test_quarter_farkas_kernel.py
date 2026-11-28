import pytest
import json
from pathlib import Path
from scripts.recover_quarter_farkas_kernel import recover
from scripts.search_counted_half_state_merges import contracted_case,quarter_code_fibers,replay_farkas


def test_exact_kernel_ignores_coefficient_approximations_after_support_proposal():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(4,4,4),
              right_weights=(0,0,0),selected=(0,3,5,6))
    ray=dict(inequality_word_duals=[(w,-1.0000000001) for w in (1,2,4,7)],
             zero_word_duals=[(w,.9999999999) for w in (0,3,5,6)])
    proof,attempts=recover(case,ray)
    assert proof is not None and proof['positive_rhs']==4
    assert proof['recovery_method']=='exact_sparse_support_integer_kernel'
    assert replay_farkas(case,proof)['all_quadratic_moments_zero']
    assert attempts[0]['kernel_dimension']==1
    bad=dict(case,selected=(0,3,5))
    with pytest.raises(ValueError):
        recover(bad,ray)


def test_wide_optin_keeps_the_same_exact_support_and_scalar_proof_gate():
    case=dict(width=24,modulus=8,left_offset=1,right_offset=1,
              left_weights=(4,4,4)+(0,)*21,right_weights=(0,)*24,selected=(0,3,5,6))
    ray=dict(inequality_word_duals=[(w,-1.) for w in (1,2,4,7)],
             zero_word_duals=[(w,1.) for w in (0,3,5,6)])
    with pytest.raises(ValueError,match='explicit bounded opt-in'):recover(case,ray)
    proof,attempts=recover(case,ray,maximum_width=25)
    assert proof and attempts[0]['kernel_dimension']==1
    assert replay_farkas(case,proof)['rhs']==4


@pytest.mark.parametrize('name',['111','112'])
def test_real154_feature_ray_exceeds_the_old_exact_recovery_feature_guard(name):
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001/round438'
    saved=json.loads((root/f'source_full{name}.json').read_text())
    base=contracted_case(source=saved['source'])
    case,_=quarter_code_fibers(base,tuple(saved['digits']),affine_phase=saved['phase'])
    entry=saved['exploratory_numeric_negative_exclusions'][0]['numeric_trial']
    case=dict(case,selected=tuple(entry['required_zero_words']))
    assert case['width']*(case['width']+1)//2+1==154
    proof,attempts=recover(case,entry['unrecovered_numeric_Farkas_ray'])
    assert proof is not None and attempts[0]['kernel_dimension']==1
    assert replay_farkas(case,proof)['rhs']>0
