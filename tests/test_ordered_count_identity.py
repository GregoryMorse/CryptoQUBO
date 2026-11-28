import copy
import numpy as np
import pytest
from tests.test_streamed_prefix_context import fixture
from compiler.streamed_prefix_context import prepare_pair,PairPrefixCountRangeOracle,_validate_pair
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.ordered_count_identity import normalize
from compiler.current_care_technology import pack


def pair():
    return fixture(),[[0,1,1,0],[0,0,1,1]]


def test_two_prefix_minor_and_range_oracle_keep_original_parent_binding():
    c,fs=pair();p=prepare_pair(c,fs)
    assert p['B'].shape==(8,5) and len(p['affine'].basis)==6
    assert p['sequential_prefix_is_NOT_standalone_catalog_leaf']
    with PairPrefixCountRangeOracle(p['problem']) as oracle:
        r=oracle.solve((0,0,0,1,1),seconds=3)
    assert r['form'] is not None
    values=p['A']@np.asarray(r['form'],dtype=np.int64)
    assert np.all((values>=0)&(values<=3))
    with pytest.raises(ValueError):StreamedCountRangeOracle(p['problem'])


@pytest.mark.parametrize('kind',['form','graph','parent','profile'])
def test_changed_two_prefix_interpolation_rejected(kind):
    c,fs=pair();p=copy.deepcopy(prepare_pair(c,fs)['problem'])
    if kind=='form':p['prefix_forms']=((0,1,0,0),p['prefix_forms'][1])
    elif kind=='graph':p['A'][0,-1]^=1
    elif kind=='parent':p['prefix_parent_problem']['C'][0,0]+=1
    else:p['profile']='invented'
    with pytest.raises(ValueError):_validate_pair(p)


def test_duplicate_affine_dependent_or_noninteger_pair_rejected():
    c,fs=pair()
    for bad in ([fs[0],fs[0]],[fs[0],[0,1,0,0]],[fs[0],[0,1,1,.5]]):
        with pytest.raises(ValueError):prepare_pair(c,bad)


def test_normalization_charges_both_prefixes_and_replays_joint_suffix():
    c,fs=pair();p=prepare_pair(c,fs)
    # The suffix is AND of the two appended prefix heads.
    f=[0,0,0,0,1,1];truth=(p['A']@np.asarray(f))//2
    c['carry']=pack(truth)^pack(p['B'][:,-1])
    r=normalize(c,p,fs,dict(count_forms=[f]))
    assert r['charged_count_outputs']==3 and r['prefix_reused_by_suffix']
    assert r['head_modes']==['orbit','carry','carry']
    assert [len(b['form']) for b in r['blocks']]==[4,5,6]
    assert r['orbit_twisted_internal_state_count']==1
    bad=copy.deepcopy(p);bad['A'][0,-1]^=1
    with pytest.raises(ValueError):normalize(c,bad,fs,dict(count_forms=[f]))
