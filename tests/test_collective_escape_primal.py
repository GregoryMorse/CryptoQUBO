import numpy as np
import pytest
from scripts.construct_collective_escape_primal import minimum_multiplier_arrays,minimum_cube_multiplier
from scripts.verify_scalar_zero_face_exclusion import integer_energy
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.verify_collective_escape_primal import reverse_word
from scripts.probe_collective_alias_chart import recover_alias_objective_obstruction


def test_exact_minimum_multiplier_uses_invalid_margin_and_preserves_source_zeros():
    factor,index=minimum_multiplier_arrays([0,1,2],[0,-3,-1],[0,1,0],16)
    assert factor==19 and index==1
    assert np.all(factor*np.asarray([0,1,2])+np.asarray([0,-3,-1])>=16*np.asarray([0,1,0]))
    with pytest.raises(ValueError):minimum_multiplier_arrays([0],[-1],[0],16)
    with pytest.raises(ValueError):minimum_multiplier_arrays([0],[0],[1],16)


def test_streamed_integer_multiplier_matches_independent_scalar_enumeration():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(0,0,0),right_weights=(0,0,0))
    old=(1,2,3,0,0,0,0);direction=(-3,1,0,0,0,0,0)
    proof=minimum_cube_multiplier(case,old,direction)
    expected=0
    for w in range(8):
        e=integer_energy(old,w,3);d=integer_energy(direction,w,3)
        if e:expected=max(expected,-(d//e))
    assert proof['multiplier']==expected==3 and proof['assignments']==8


def test_positive_context_cube_cut_is_not_an_unconditional_arithmetic_cut():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(0,0,0),right_weights=(0,0,0),selected=(0,3,5,6))
    assert find_parity_cube_obstruction(case,require_all_invalid=False) is None
    proof=find_parity_cube_obstruction(case,require_all_invalid=False,positive_words=(1,))
    assert proof['positive_rhs']==1 and proof['extra_positive_word_context']==[1]
    with pytest.raises(ValueError):replay_farkas(case,proof)
    assert replay_farkas(case,proof,positive_words=(1,))['ONLY_with_declared_positive_context']
    with pytest.raises(ValueError):find_parity_cube_obstruction(case,positive_words=(0,))


def test_reverse_coordinate_map_is_an_exact_involution():
    for word in range(32):assert reverse_word(reverse_word(word,5),5)==word


def test_conditional_alias_dual_requires_positive_context_to_replay():
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(0,0,0),right_weights=(0,0,0))
    selected=(0,3,5,6);proposal=dict(inequality_word_weights=[(w,1.) for w in (1,2,4,7)],zero_word_weights=[(w,-1.) for w in selected])
    proof=recover_alias_objective_obstruction(case,selected,proposal,positive_words=(1,))
    assert proof['positive_rhs']==1
    with pytest.raises(ValueError):replay_farkas(dict(case,selected=selected),proof)
    assert replay_farkas(dict(case,selected=selected),proof,positive_words=(1,))['rhs']==1
