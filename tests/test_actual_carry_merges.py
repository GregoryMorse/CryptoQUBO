from itertools import combinations
import pytest
from scripts.prepare_actual_carry_merges import merge_pair
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.filter_projected_teacher_zero_closure import inverse_mod
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate
import numpy as np


def test_all28pair_merges_preserve_all256parities_and_are_two_to_one():
    pairs=tuple(combinations(range(8),2));assert len(pairs)==28
    for pair in pairs:
        codes=[merge_pair(v,pair)for v in range(256)]
        assert len(set(codes))==128
        assert all((v.bit_count()^c.bit_count())%2==0 for v,c in enumerate(codes))
        assert all(codes.count(v)==2 for v in range(128))


def test_explicit_wider_care_format_has_bounded_dimensions_and_literal_codes():
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=33,outputs=7,input_words=[0,1<<32],
        variants=[dict(output_codes=[0,1])])
    _,teacher,target=care_geometry(data,0)
    assert teacher=={0,(1<<32)+(1<<33)}and target=={0:0,1<<32:1}
    data['outputs']=10
    with pytest.raises(ValueError,match='bounded'):care_geometry(data,0)


def test_wider_feature_rank_guard_remains_bounded_and_modular_inverse_is_exact():
    A=np.zeros((2,821),dtype=np.int8);A[0,0]=1;A[1,820]=1
    assert modular_rank_certificate(A)['rank']==2
    assert inverse_mod(np.asarray([[1,1],[0,1]])).tolist()==[[1,65520],[0,1]]


def test_compact_input_XOR_gauges_materialize_exactly_and_change_parity_as_declared():
    data=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=33,outputs=7,input_words=[0,1<<32],
        base_codebooks=[[0,1]],variants=[dict(base_codebook_index=0,xor_input_axis=32,xor_output_axis=6)])
    record,teacher,target=care_geometry(data,0)
    assert record['output_codes']==(0,65)and target=={0:0,1<<32:0}
    assert teacher=={0,(1<<32)+(65<<33)}
