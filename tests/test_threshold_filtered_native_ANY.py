import copy
import pytest
from scripts.probe_small_chart_cube_sat_lp import run,replay
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_filtered_native_search_replays_known_parity_cell_and_warm_proofs(tmp_path):
    chart=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4])
    cold=run(chart,tmp_path/'cold.json',seconds=2,maximum_cuts=0)
    assert replay(cold)['complete_positive_verified']
    warm=run(chart,tmp_path/'warm.json',seconds=2,warm_native=cold,use_threshold_grammar=True)
    assert replay(warm)['complete_positive_verified']
    assert warm['threshold_selector_grammar']['classes']
    assert warm['cube_census']['reused_verified_native_cube_cuts']


def test_warm_chart_cannot_be_rebound_to_different_decoder_ports(tmp_path):
    chart=compile_shared_inverse_leaf(13)
    old=run(chart,tmp_path/'old.json',seconds=2,maximum_cuts=0)
    changed=copy.deepcopy(chart);changed['left_offset']=(changed['left_offset']+1)%13
    with pytest.raises(ValueError,match='context|decoder'):
        run(changed,tmp_path/'bad.json',seconds=2,warm_native=old,use_threshold_grammar=True)


def test_true_512_question_has_checked_grammar_cuts_not_universal_zero_cuts(tmp_path):
    chart=dict(modulus=512,target=1,variables=11,auxiliary_bits=0,left_offset=49,right_offset=209,
        left_weights=[426,460,312,464,224,64,128,256,256,320,64],
        right_weights=[2,4,8,496,32,448,384,0,256,0,0])
    result=run(chart,tmp_path/'question.json',seconds=2,maximum_cuts=0,use_threshold_grammar=True,
        maximum_classifier_circuits=128,maximum_models=1)
    assert result['initial_classifier_conflicts']>0
    assert replay(result)['exact_classifier_conflicts_replayed']>=128
    changed=copy.deepcopy(result);changed['exact_classifier_conflicts'][0]['positive_integer_weights'][0]+=1
    with pytest.raises(ValueError,match='exactly zero'):replay(changed)
