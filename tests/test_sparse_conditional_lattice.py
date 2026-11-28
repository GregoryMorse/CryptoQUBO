import numpy as np
from scripts.recover_sparse_conditional_lattice import independent_rows_mod_prime,nearest


def test_modular_independent_row_selection_is_exact_on_small_matrix():
    A=np.asarray([[1,2,3],[2,4,6],[0,1,1],[1,3,4]],dtype=np.int64)
    selected=independent_rows_mod_prime(A)
    assert len(selected)==2
    assert np.linalg.matrix_rank(A[selected])==2


def test_nearest_plane_candidate_is_an_integer_row_combination():
    B=np.asarray([[1,1,0],[0,1,1]],dtype=np.int64)
    candidate,coordinates=nearest(B,np.asarray([2.,3.,1.]))
    assert np.array_equal(candidate,coordinates@B)
    assert np.array_equal(candidate,[2,3,1])
