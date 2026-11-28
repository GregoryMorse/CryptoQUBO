import pytest
from scripts.prune_split_digit_labels import prune_digits


def test_unit_equations_prune_the_whole_digit_family_not_just_sampled_labels():
    case=dict(width=5,modulus=16,left_offset=0,right_offset=0,
        left_weights=(6,2,0,1,0),right_weights=(0,0,2,0,1),
        state_split=dict(axes=(0,),clones=(1,)),original_offset_case=dict(left_weights=(8,)))
    word=(1<<1)|(1<<2)|(1<<3)|(1<<4)
    proof=dict(inequality_word_weights=((word,3),),zero_word_weights=(),rhs=3,full_weighted_coefficient_l1=1)
    result=prune_digits(case,proof)
    assert result['candidate_digits']==[10] and result['admissible_digits']==14 and result['pruned_digits']==13
    assert result['exact_all_digit_replay_verified']
    with pytest.raises(ValueError):prune_digits(case,dict(proof,zero_word_weights=((word,-1),)))


def test_high_orbit_truth_invariance_does_not_require_even_core_digits():
    for m in (64,128):
        H=m//8
        for x in range(m):
            for y in range(m):
                for delta in range(0,m,H):
                    assert (x*y%m==1)==(((x-delta)*(y+delta))%m==1)
