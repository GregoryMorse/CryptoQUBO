import numpy as np
from compiler.native_integer_zero_lattice import from_rref
from scripts.recover_dyadic_zero_lattice import exact_determinant


def test_full_native_kernel_recovers_an_integer_vector_missed_by_cleared_basis():
    Z=np.asarray([[2,-1]],dtype=np.int64)
    B,p=from_rref(Z,[[2,-1]],2,[0])
    assert B.tolist()==[[1,2]]and p['free_coordinate_lattice_index']==2
    # The cleared generator(2,4)is a proper index2sublattice,not the full one.
    assert abs(exact_determinant([[4]]))//p['free_coordinate_lattice_index']==2


def test_two_prime_lifts_enforce_the_whole_denominator():
    Z=np.asarray([[4,-1,-2]],dtype=np.int64)
    B,p=from_rref(Z,[[4,-1,-2]],4,[0])
    assert not np.any(Z@B.T)and p['free_coordinate_lattice_index']==4
    assert len(p['prime_lift_levels'])==2


def test_bad_RREF_cannot_claim_full_native_saturation():
    try:from_rref(np.asarray([[2,-1]],dtype=np.int64),[[2,1]],2,[0])
    except ValueError:pass
    else:raise AssertionError('non-equivalent RREF accepted')
