import json
from scripts.polish_selected_coordinate_frontier import ranked_seeds,run,teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_ranked_portfolio_keeps_more_than_only_the_first_best_seed():
    first=compile_shared_inverse_leaf(13);other=dict(first,coefficients=tuple(2*v for v in first['coefficients']))
    assert len(ranked_seeds([first,other,first],13,8))==2
    assert len(ranked_seeds([first,other],13))==1


def test_original_teacher_scope_can_release_accidental_extra_zeroes(tmp_path):
    seed=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],coefficients=[-1,-1,-1,1,1,1,1],
        mapped_source_zero_words=[1,3])
    assert len(verify_shared_leaf(seed)['all_zero_words'])==6
    source=tmp_path/'source.json';output=tmp_path/'polish.json'
    atomic_json(source,dict(records=[dict(candidate=seed)]))
    run([source],output,[3],seconds=3,teacher_care=True)
    result=json.loads(output.read_bytes())['records'][0]
    assert result['required_zero_scope']=='original_teacher_care'
    assert result['chart']['mapped_source_zero_words']==[1,3]
    assert verify_shared_leaf(result['candidate'])['unit_pairs']==2


def test_teacher_witnesses_follow_the_exact_saved_complement_gauge():
    from sat_qubo.shared_inverse_leaf import complement_shared_leaf
    seed=dict(modulus=3,target=1,variables=3,auxiliary_bits=0,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],coefficients=[-1,-1,-1,1,1,1,1],
        mapped_source_zero_words=[1,3])
    changed=complement_shared_leaf(seed,1);zeros=verify_shared_leaf(changed)['all_zero_words']
    words,transport=teacher_words_in_current_frame(changed,zeros)
    assert words==[0,2]and transport['complement_word']==1
