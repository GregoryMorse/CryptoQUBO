import copy
import pytest
from scripts.audit_real_coordinate_conflicts import replay


def fixture():
    # All even-parity inputs valid; a quadratic cannot vanish at all four
    # and be strictly positive at every odd-parity input.
    chart=dict(modulus=2,target=1,variables=3,left_offset=1,left_weights=[1,1,1],
        right_offset=1,right_weights=[0,0,0])
    return dict(chart=chart,care_words=[0,3,5,6],exact_farkas=dict(
        gap_rows=[1,2,4,7],gap_weights=[1]*4,zero_rows=[0,3,5,6],zero_weights=[-1]*4,
        strict_integer_contradiction=4))


def test_literal_arithmetic_and_feature_identity_replay_without_solver():
    result=replay(fixture())
    assert result['strict_integer_contradiction']==4
    assert result['dense_cube_allocated']is False


@pytest.mark.parametrize('mutation',['weight','decoder','care'])
def test_scalar_conflict_replay_rejects_changed_material(mutation):
    r=copy.deepcopy(fixture())
    if mutation=='weight':r['exact_farkas']['gap_weights'][0]+=1
    elif mutation=='decoder':r['chart']['right_offset']=0
    else:r['care_words'].remove(0)
    with pytest.raises(ValueError):replay(r)
