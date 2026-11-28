import numpy as np
import pytest
from scripts.probe_dyadic_half_weight_state_fold import chart
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,RIGHT,folded_bits


def test_half_weight_parity_charts_preserve_all4096_unit_inverses():
    for group in ((9,11),(10,11),(9,10,11)):
        case=chart(group,11);n=case['n'];l=len(case['left'])
        raw=((np.arange(2048,dtype=np.uint64)[:,None]>>np.arange(11,dtype=np.uint64))&1).astype(np.int64)
        local=((case['words'][:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        left=np.column_stack((raw,local[:,8:]));x=(1+left@np.asarray(case['left']))%4096
        y=(1+raw@np.asarray(RIGHT))%4096
        assert np.all(x*y%4096==1) and len(set(zip(map(int,x),map(int,y))))==2048
        assert l+11 in (32,33) and n in (18,19)


def test_functional_domains_leave_only_the_new_output_free():
    for group in ((9,11),(10,11),(9,10,11)):
        case=chart(group)
        assert not np.any(case['zero']@np.asarray(case['domain']))
        assert not np.any(case['flipped']@np.asarray(case['domain']))


@pytest.mark.parametrize('group',[(9,11),(10,11),(9,10,11)])
@pytest.mark.parametrize('twist',[(0,),(8,),(0,8),(0,1,2,5,6,7,8,12,13,15)])
def test_top_weight_parity_gauge_decoder_identity(group,twist):
    case=chart(group,11,twist);n=case['n']
    raw=((np.arange(2048,dtype=np.uint64)[:,None]>>np.arange(11,dtype=np.uint64))&1).astype(np.int64)
    local=((case['words'][:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    x=(1+np.column_stack((raw,local[:,8:]))@np.asarray(case['left']))%4096
    y=(1+raw@np.asarray(RIGHT))%4096
    assert np.all(x*y%4096==1) and len(set(zip(map(int,x),map(int,y))))==2048
    assert np.all(np.asarray(case['left'])!=0)
    assert not np.any(case['zero']@np.asarray(case['domain']))
    assert not np.any(case['flipped']@np.asarray(case['domain']))


def test_parity_gauge_rejects_a_hidden_auxiliary():
    with pytest.raises(ValueError,match='hidden zero-weight'):
        chart((9,11),twist=(8+9,))
