import pytest
from scripts.probe_arithmetic_frontier_ANY import select_any,independent_groups
from compiler.inverse_witness_groups import census


def row(m,key,forced=0):
    return dict(modulus=m,variables=12 if m==49 else 15,singleton_unit_groups=forced,
                unit_groups=42,valid_native_words=100,partition_key=key)


def test_selection_is_round_robin_and_does_not_starve_primes():
    rows=[row(49,str(i))for i in range(12)]+[row(53,'prime53'),row(67,'prime67')]
    assert [r['modulus']for r in select_any(rows,maximum=4)]==[49,53,67,49]


def test_only_exact_ANY_exclusions_are_removed_from_the_live_queue():
    impossible=row(49,'impossible');impossible['mandatory_result']=dict(status='ANY_decoder_excluded_by_mandatory_zero_conflict')
    unresolved=row(49,'unresolved');unresolved['mandatory_result']=dict(status='mandatory_zero_relaxation_unresolved_NOT_exclusion')
    assert select_any([impossible,unresolved])==[unresolved]


def test_independent_native_group_binding_does_not_trust_a_census_hash_alone():
    chart=dict(modulus=3,target=1,variables=1,left_offset=1,right_offset=1,left_weights=[1],right_weights=[1])
    groups=census(chart);assert independent_groups(chart,groups)['assignments']==2
    groups['groups']=[[0,1]]
    with pytest.raises(ValueError):independent_groups(chart,groups)
