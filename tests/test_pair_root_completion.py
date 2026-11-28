import numpy as np
from scripts.complete_pair_root_partners import integer_nullspace


def test_partial_row_kernel_is_exact_and_full_rank_forces_unique_trivial_partner():
    A=np.asarray([[1,0,0],[1,1,0],[1,0,1]],dtype=np.int64)
    K,cert=integer_nullspace(A)
    assert not K and cert['rank']==3
    K,cert=integer_nullspace(A[:2]);assert cert['rank']==2 and len(K)==1
    assert np.array_equal(A[:2]@np.asarray(K).T,np.zeros((2,1)))
    assert tuple(abs(a)for a in K[0])==(0,0,1)
