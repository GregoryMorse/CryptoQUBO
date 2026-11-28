import pytest
from scripts.audit_mandatory_ANY_exclusions import scalar_groups
from compiler.inverse_witness_groups import census


def fixture():
    return dict(modulus=3,target=1,variables=2,left_offset=1,right_offset=1,
        left_weights=[1,0],right_weights=[1,0])


def test_independent_scalar_gray_census_matches_native_words_not_just_counts():
    chart=fixture();scalar=scalar_groups(chart);vector=census(chart)
    assert scalar['groups']==vector['groups']==[[0,2],[1,3]]
    assert scalar['exact_partition_key']==vector['exact_partition_key']
    assert scalar['assignments']==4 and scalar['forced_zero_words']==[]


def test_missing_unit_is_not_a_global_ANY_exclusion_certificate():
    chart=fixture();chart['right_offset']=0;chart['right_weights']=[0,0]
    with pytest.raises(ValueError):scalar_groups(chart)
