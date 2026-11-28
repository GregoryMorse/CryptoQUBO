import copy
import pytest
from compiler.capped_quadratic_conflict import replay


def fixture():
    chart=dict(modulus=3,target=1,variables=1,left_offset=1,left_weights=[1],right_offset=1,right_weights=[0])
    proof=dict(gap_terms=[dict(kind='native',word=1,weight=1),dict(kind='coefficient_upper',axis=0,weight=1)],
        zero_rows=[0],zero_weights=[-1],strict_integer_contradiction=1)
    return chart,proof


def test_cap_zero_excludes_a_relation_whose_exact_penalty_is_one_bit():
    chart,proof=fixture()
    assert replay(chart,[0],0,proof)['strict_integer_contradiction']==1


@pytest.mark.parametrize('kind',['cap','weight','decoder'])
def test_capped_scalar_certificate_rejects_changed_material(kind):
    chart,proof=copy.deepcopy(fixture());cap=0
    if kind=='cap':cap=1
    elif kind=='weight':proof['gap_terms'][0]['weight']=2
    else:chart['right_offset']=0
    with pytest.raises(ValueError):replay(chart,[0],cap,proof)
