from itertools import combinations
import pytest
from compiler.dual_guided_count_directions import physical_pair_extensions
from compiler.paired_count_span import difference_envelope


@pytest.mark.parametrize('width,directions,target',[(3,[3],4),(4,[3],8),(4,[3,5],32)])
def test_weight_two_scan_agrees_with_all_individual_whole_envelopes(width,directions,target):
    q = [1 << i for i,_ in enumerate(combinations(range(width),2))]
    original = difference_envelope(q,width,[],target,directions)
    assert original['status'].startswith('target_OUTSIDE')
    r = physical_pair_extensions(q,width,[],target,directions)
    expected = []
    for i,j in combinations(range(width),2):
        u = (1 << i)|(1 << j)
        e = difference_envelope(q,width,[],target,[*directions,u])
        if e['status'].startswith('target_IN'):
            expected.append(u)
    assert [v['direction'] for v in r['inside_extensions']] == expected
    assert r['physical_pairs_tested'] == width*(width-1)//2


def test_existing_target_is_not_misreported_as_new_direction_success():
    r = physical_pair_extensions([1,2,4],3,[],1,[3])
    assert r['status'] == 'source_envelope_already_contains_target'
    assert r['inside_extensions'] == []
