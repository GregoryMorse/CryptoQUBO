import copy
import pytest
from compiler.fixed_chart_coefficient_dual import verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def fixture():
    leaf = dict(modulus=3,target=1,variables=2,auxiliary_bits=0,coefficients=[1,1,-2,0],
        left_offset=1,right_offset=1,left_weights=[1,0],right_weights=[0,1])
    c = dict(source_fingerprint=inverse_leaf_fingerprint(leaf),excluded_maxQ_cap=1,rows=[
        dict(kind='cube',index=1,weight=1),dict(kind='cube',index=2,weight=1),
        dict(kind='zero',index=3,weight=-1),dict(kind='zero',index=0,weight=-1),
        dict(kind='lower',index=2,weight=1)])
    return leaf,c


def test_exact_dual_proves_two_is_needed_for_the_equality_chart():
    leaf,c = fixture()
    r = verify(leaf,c)
    assert r['integer_maxQ_lower_bound'] == 2
    assert r['exact_positive_contradiction'] == 1


@pytest.mark.parametrize('change',['weight','cap','row','source'])
def test_changed_dual_or_source_fails_exact_replay(change):
    leaf,c = copy.deepcopy(fixture())
    if change == 'weight':
        c['rows'][0]['weight'] += 1
    elif change == 'cap':
        c['excluded_maxQ_cap'] = 2
    elif change == 'row':
        c['rows'][2]['index'] = 1
    else:
        c['source_fingerprint'] = 'changed'
    with pytest.raises(ValueError):
        verify(leaf,c)
