from itertools import product
import numpy as np
from compiler.finite_field_sign_rechart import nullspace,inverse,enumerate_sign_recharts


def test_modular_kernel_and_inverse():
    A=np.asarray([[1,2,3],[2,1,0]],dtype=np.int64);N=nullspace(A,5)
    assert not np.any(A@N%5)
    M=np.asarray([[1,2],[3,2]],dtype=np.int64)
    assert np.array_equal(M@inverse(M,5)%5,np.eye(2,dtype=np.int64))


def test_sign_rechart_can_turn_nonlinear_state_into_nonzero_radix_digit():
    bits=np.asarray(list(product((0,1),repeat=2)),dtype=np.int64);z=bits[:,0]*bits[:,1]
    D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits,z]);old=bits[:,0]+2*bits[:,1]
    report=enumerate_sign_recharts(D,old,5)
    assert report['coefficient_realizations_exhaustive']
    assert any(not c['zero_digit_columns']for c in report['candidates'])
    for c in report['candidates']:assert np.array_equal((D@np.asarray(c['coefficients']))**2%5,old**2%5)


def test_rank_deficient_design_keeps_nullspace_realizations():
    D=np.asarray([[1,0,0,0],[1,1,0,0],[1,1,1,1]],dtype=np.int64);old=np.asarray([0,1,2])
    report=enumerate_sign_recharts(D,old,3)
    assert report['coefficient_nullity']==1 and report['coefficient_realizations_exhaustive']
    assert any(not c['zero_digit_columns']for c in report['candidates'])
