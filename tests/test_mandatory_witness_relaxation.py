import pytest
from compiler.mandatory_witness_relaxation import forced_words,bind_exclusion


def test_only_singleton_groups_create_mandatory_zero_equations():
    assert forced_words([[0],[1,3],[2],[4,5]])==[0,2]
    with pytest.raises(ValueError):forced_words([[0,1],[1,2]])


def test_fixed_section_conflict_cannot_exclude_optional_parity_witnesses():
    chart=dict(modulus=2,target=1,variables=3,left_offset=1,left_weights=[1,1,1],right_offset=1,right_weights=[0,0,0])
    proof=dict(gap_rows=[1,2,4,7],gap_weights=[1]*4,zero_rows=[0,3,5,6],zero_weights=[-1]*4,strict_integer_contradiction=4)
    with pytest.raises(ValueError):
        bind_exclusion(chart,proof,dict(groups=[[0,3,5,6]],exact_partition_key='one_optional_group'))
