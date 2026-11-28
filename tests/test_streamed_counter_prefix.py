import copy
import numpy as np
import pytest
from compiler.streamed_counter_prefix import prepare,validate,normalize,CounterPrefixRangeOracle
from compiler.streamed_count_context import PROFILE,StreamedCountRangeOracle
from compiler.integer_count_range import _prepare_affine
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def fixture():
    B=np.asarray([[w >> i&1 for i in range(4)] for w in range(16)],dtype=np.int64)
    A=np.column_stack((np.ones(16,dtype=np.int64),B));p=_prepare_affine(A)
    p.update(profile=PROFILE,source_fingerprint='test-only-counter-care',source_modulus=16)
    return dict(profile=PROFILE,A=A,B=B,problem=p,affine=BinarySpan(((1 << 16)-1,*map(pack,B.T))),
        carry=0,labels=np.zeros(16,dtype=np.int64),source_fingerprint=p['source_fingerprint'])


def test_two_output_counter_is_full_original_graph_and_both_states_charged():
    c=fixture();p=prepare(c,[0,1,1,1,1])
    assert p['B'].shape==(16,6) and len(p['affine'].basis)==7
    assert np.array_equal(p['B'][:,-2],(c['B'].sum(axis=1) >> 1)&1)
    assert np.array_equal(p['B'][:,-1],(c['B'].sum(axis=1) >> 2)&1)
    with pytest.raises(ValueError):StreamedCountRangeOracle(p['problem'])
    with CounterPrefixRangeOracle(p['problem']) as oracle:r=oracle.solve((0,0,0,0,1,1),seconds=3)
    assert r['form'] is not None
    c['carry']=pack(p['B'][:,-2])^pack(p['B'][:,-1])
    r=normalize(c,p,[0,1,1,1,1],dict(count_forms=[]))
    assert r['charged_count_outputs']==2 and r['head_modes']==['carry','carry']
    assert r['blocks'][0]['weights']==[2,4]


@pytest.mark.parametrize('kind',['form','graph','parent','profile'])
def test_counter_prefix_binding_rejects_changes(kind):
    p=copy.deepcopy(prepare(fixture(),[0,1,1,1,1])['problem'])
    if kind=='form':p['counter_form']=(0,1,1,1,0)
    elif kind=='graph':p['A'][0,-1]^=1
    elif kind=='parent':p['prefix_parent_problem']['C'][0,0]+=1
    else:p['profile']='invented'
    with pytest.raises(ValueError):validate(p)


def test_counter_range_and_independent_frame_guards():
    for f in ([0,3,3,3,3],[0,1,1,1,0],[0,1,1,1,.5]):
        with pytest.raises(ValueError):prepare(fixture(),f)


def test_complete_small_bank_meet_in_middle_matches_exhaustive_subsets():
    from scripts.probe_counter_ordered_prefix import half_table,cover
    columns=[1,2,4,3,6,5];table=half_table(columns)
    for target in range(8):
        answer=cover(table,target);cost=99
        for mask in range(1 << len(columns)):
            value=0
            for i,c in enumerate(columns):
                if mask >> i&1:value^=c
            if value==target:cost=min(cost,mask.bit_count())
        assert answer is not None and answer.bit_count()==cost
