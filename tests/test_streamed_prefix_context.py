import copy
import numpy as np
import pytest
from compiler.streamed_count_context import PROFILE,prepare_leaf,StreamedCountRangeOracle
from compiler.streamed_prefix_context import prepare,PrefixCountRangeOracle,_validate
from compiler.integer_count_range import _prepare_affine,verify
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def fixture():
    # Full3-input domain; a virtual prefix context is explicitly not a leaf.
    B=np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)],dtype=np.int64)
    A=np.column_stack((np.ones(8,dtype=np.int64),B));p=_prepare_affine(A)
    p.update(profile=PROFILE,source_fingerprint='test-only-original-care',source_modulus=8)
    return dict(profile=PROFILE,A=A,B=B,problem=p,
        affine=BinarySpan(((1 << 8)-1,*map(pack,B.T))),carry=0,labels=np.zeros(8,dtype=np.int64),
        source_fingerprint=p['source_fingerprint'])


def test_prefix_is_exactly_extended_and_is_not_a_catalog_leaf():
    p=prepare(fixture(),[0,1,1,1])
    assert p['sequential_prefix_is_NOT_standalone_catalog_leaf']
    assert np.array_equal(p['B'][:,-1],p['B'][:,:3].sum(axis=1)//2)
    assert len(p['affine'].basis)==5
    with pytest.raises(ValueError):StreamedCountRangeOracle(p['problem'])


def test_ordered_range_oracle_replays_integer_values_on_every_augmented_row():
    p=prepare(fixture(),[0,1,1,1])
    with PrefixCountRangeOracle(p['problem']) as oracle:
        result=oracle.solve((1,1,0,1),seconds=3)
    assert result['form'] is not None
    assert verify(p['problem'],(1,1,0,1),result['form'])


@pytest.mark.parametrize('what',['form','graph','parent','profile'])
def test_changed_prefix_or_parent_minor_is_rejected(what):
    p=copy.deepcopy(prepare(fixture(),[0,1,1,1])['problem'])
    if what=='form':p['prefix_form']=(0,1,1,0)
    elif what=='graph':p['A'][0,-1]^=1
    elif what=='parent':p['prefix_parent_problem']['C'][0,0]+=1
    else:p['profile']='invented'
    with pytest.raises(ValueError):_validate(p)


def test_redundant_or_out_of_range_prefixes_are_not_silently_added():
    for f in ([0,1,0,0],[0,3,3,3],[0,1,1,.5]):
        with pytest.raises(ValueError):prepare(fixture(),f)
