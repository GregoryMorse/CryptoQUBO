import itertools
import numpy as np
import pytest
from scripts.search_retained_state_fanout import verify_fanout


def test_two_outputs_reuse_the_same_retained_controller_only_once():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    N=np.asarray([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[-1,0,0,1]],dtype=np.int64);minor=[0,4,2,1]
    forms=np.asarray([[0,1,1,0]]*5);roots=np.asarray([[0,1,0,0],[0,0,1,0]],dtype=np.int64)
    desc=np.asarray([[0,0,1,0],[0,0,-1,0]],dtype=np.int32);carry=(A@forms[0])//2
    audit=verify_fanout(A,N,minor,carry,forms,roots,desc,30,[0,1])
    assert audit['outputs']==3
    assert audit['integer_equation_terms'][1]['output_terms']==[(0,1),(1,-2)]
    assert audit['integer_equation_terms'][2]['output_terms']==[(0,1),(2,-2)]
    with pytest.raises(ValueError):verify_fanout(A,N,minor,carry,forms,roots,desc,15,[0,1])
    mixed=np.asarray([[0,0,1,0],[5,0,-2,0]],dtype=np.int32)
    assert verify_fanout(A,N,minor,carry,forms,roots,mixed,30,[0,1],forms)['outputs']==3
