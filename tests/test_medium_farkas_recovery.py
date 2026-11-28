import numpy as np
import pytest
from compiler.medium_farkas_recovery import recover


def test_exact130_support_contradiction_exercises_new_profile_not_old128_guard():
    F=np.vstack((np.eye(129,dtype=np.int8),np.ones((1,129),dtype=np.int8)))
    bounds=np.asarray([1]*129+[0],dtype=np.int8)
    proof=recover(F,bounds,[129],[-1.]*129+[0.],[1.])
    assert proof is not None and proof['candidate_numerical_support']==130
    assert len(proof['gap_rows'])==129 and proof['zero_rows']==[129]
    assert proof['strict_integer_contradiction']==129 and proof['legacy_support_guards_UNCHANGED']
    assert proof['gap_weights']==[1]*129 and proof['zero_weights']==[-1]


def test_medium_profile_does_not_accept_small_or_oversized_features():
    for n in (128,161):
        with pytest.raises(ValueError):recover(np.zeros((2,n),dtype=np.int8),np.zeros(2,dtype=np.int8),[0],[0.,0.],[0.])
