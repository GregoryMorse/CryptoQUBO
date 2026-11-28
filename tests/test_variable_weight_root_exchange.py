from itertools import product
import numpy as np
from scripts.probe_variable_weight_root_exchange import verify_point


def test_majority_and_higher_weight_sparse_count_root():
    B=np.asarray([[1,*bits]for bits in product((0,1),repeat=3)],dtype=np.int64)
    h=(B[:,1:].sum(axis=1)>=2).astype(np.int64)
    assert verify_point(B,h,[0,1,1,1],2)
    assert not verify_point(B,h,[0,1,1,1],3)
    # A genuine weight3 graph on sparse care,not a full0..3counter.
    C=np.asarray([[1,0,0],[1,1,1]],dtype=np.int64)
    assert verify_point(C,np.asarray([0,1]),[0,1,2],3)
    assert not verify_point(C,np.asarray([0,1]),[0,1,2],1)
