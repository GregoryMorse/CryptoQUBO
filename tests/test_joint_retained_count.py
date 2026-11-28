import itertools
import numpy as np
from scripts.export_joint_retained_count import exact_minor
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def test_signed_coefficient_bit1_identity_eliminates_only_free_parent_phase():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=2)],dtype=np.int64)
    u=A[:,1]*A[:,2];B=np.column_stack([A,u]);free=BinarySpan(bit_column(A[:,j])for j in range(3));checked=0
    for form in itertools.product(range(-2,4),repeat=4):
        c=np.asarray(form);S=B@c
        if c[0]%2 or np.any((S<0)|(S>3)):continue
        value=np.zeros(len(A),dtype=np.int64)
        for i,j in itertools.combinations(range(1,4),2):value^=(c[i]&1)*(c[j]&1)*(B[:,i]*B[:,j])
        value^=((c[3]//2)&1)*u
        assert free.reduce(bit_column(value^(S//2)))[0]==0;checked+=1
    assert checked>10


def test_rational_minor_does_not_require_or_guess_integer_inverse():
    B=np.column_stack([np.ones(5,dtype=np.int64),np.vstack([np.zeros((1,4),dtype=np.int64),np.ones((4,4),dtype=np.int64)-np.eye(4,dtype=np.int64)])])
    rows,M,D,C,low,high=exact_minor(B)
    assert D==3
    assert np.array_equal(M@B[rows],D*np.eye(5,dtype=np.int64))
    for c in itertools.product(range(-1,2),repeat=5):
        S=B@np.asarray(c)
        if np.all((S>=0)&(S<=3)):assert np.all(low<=c)and np.all(c<=high)
