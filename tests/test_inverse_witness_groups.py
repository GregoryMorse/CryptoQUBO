import copy
import pytest
from compiler.inverse_witness_groups import census


def fixture():
    return dict(modulus=3,target=1,variables=2,left_offset=1,right_offset=1,
        left_weights=[1,0],right_weights=[1,0])


def test_redundant_encodings_are_grouped_not_all_forced_to_zero():
    result=census(fixture())
    assert result['groups']==[[0,2],[1,3]]
    assert result['forced_zero_words']==[]
    assert result['log2_possible_sections']==2


def test_inverse_unit_relabelling_has_the_same_exact_selection_partition():
    first=fixture();second=copy.deepcopy(first)
    second.update(left_offset=2,right_offset=2,left_weights=[2,0],right_weights=[2,0])
    assert census(first)['exact_partition_key']==census(second)['exact_partition_key']
    assert census(first)['groups']!=census(second)['groups']


def test_missing_units_are_not_hidden_by_an_ambiguous_subset():
    point=fixture();point.update(left_weights=[0,0],right_weights=[0,0])
    with pytest.raises(ValueError):census(point)
