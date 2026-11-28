import numpy as np
import pytest
from scripts.search_any_high_sector_cell import any_sector_case
from scripts.search_high_sector_sat_lp import selector_master,verify_record


@pytest.mark.parametrize('exponent,low_rewrite',[(10,'original'),(11,'original'),(11,'majority_pair')])
def test_lossless_top_complement_and_swap_always_reach_the_two_symmetry_anchors(exponent,low_rewrite):
    case=any_sector_case(exponent,low_rewrite);g=case['bits'].shape[1];width=g-2;mask=3<<width
    groups=case['groups'];variables,clauses,digest=selector_master(case)
    odd=next(i for i,group in enumerate(groups) if (group[0]>>width).bit_count()%2)
    rng=np.random.default_rng(381)
    for _ in range(128):
        selected=[group[int(rng.integers(2))] for group in groups]
        if selected[0]&mask:selected=[row^mask for row in selected]
        if selected[odd]!=groups[odd][0]:
            selected=[(row&~mask)|(((row>>width)&1)<<(width+1))|(((row>>(width+1))&1)<<width) for row in selected]
        assert selected[0]==groups[0][0] and selected[odd]==groups[odd][0]
        assert all(row in group for row,group in zip(selected,groups))
    assert clauses[-2:]==[[variables[groups[0][0]]],[variables[groups[odd][0]]]]
    record=dict(exponent=exponent,low_rewrite=low_rewrite,family_sha256=digest,exact_Farkas_conflicts=[],
        scoped_infeasibility_independently_proved=False,best_certificate=None)
    assert verify_record(record)['exact_integer_conflicts_replayed']==0
    with pytest.raises(ValueError,match='family'):
        verify_record(dict(record,family_sha256='wrong'))


def test_majority_low_rechart_is_a_different_complete30_port_ANY_family():
    original=any_sector_case(11);majority=any_sector_case(11,'majority_pair')
    assert selector_master(original)[2]!=selector_master(majority)[2]
    assert majority['bits'].shape[1]+majority['problem']['k']+10==30
    assert len(majority['groups'])==64 and all(len(group)==2 for group in majority['groups'])
    assert all(np.all(majority['valid'][list(group)]) for group in majority['groups'])
