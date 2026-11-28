import numpy as np
import pytest
from compiler.promised_counter_cell import synthesize,matrix


def test_full_adder_count_graph_and_all_wrong_output_codes():
    care={w:(w.bit_count()%2)|((w.bit_count()//2)<<1) for w in range(8)}
    result=synthesize(3,care,seconds=1)
    assert result['candidate']
    cell=result['candidate'];q=cell['coefficients'];E=matrix(5)@np.asarray(q,dtype=np.int64)
    assert min(E)>=0
    for w,code in care.items():
        assert E[w|(code<<3)]==0
        assert all(E[w|(bad<<3)]>=1 for bad in range(4) if bad!=code)
    assert cell['wrong_reachable_gap']>=1 and cell['all_local_assignments_checked']==32


def test_invalid_code_and_unbounded_proposal_rejected():
    with pytest.raises(ValueError):
        synthesize(2,{0:4})
    with pytest.raises(ValueError):
        synthesize(2,{0:0},seconds=100)
