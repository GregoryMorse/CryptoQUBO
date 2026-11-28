from itertools import product
import numpy as np
import pytest
from scripts.synthesize_affine_teacher_root import verify_root,verify_dual,recover_dual


def test_majority_root_excludes_wrong_output_without_assuming_its_inputs_are_globally_boolean():
    A=np.asarray([[1,*bits,int(sum(bits)>=2)]for bits in product((0,1),repeat=3)],dtype=np.int64)
    check=verify_root(A,[0,1,1,1,-2],4)
    assert check['every_single_last_bit_flip_has_strict_positive_penalty']
    with pytest.raises(ValueError):verify_root(A,[0.,1.,1.,1.,-2.],4)
    with pytest.raises(ValueError):verify_root(A,[0,1,1,1,-1],4)


def test_no_adjacent_root_certificate_is_replayed_in_original_coefficients():
    # Two identical prefix rows with opposite output labels force |b|<=1.
    A=np.asarray([[1,0,0],[1,0,1]],dtype=np.int64)
    cert=dict(lower_weights=[(1,-1)],upper_weights=[(0,1)],output_bound_weight=1,negative_rhs=-1)
    assert verify_dual(A,2,cert)['negative_rhs']==-1
    bad=dict(cert,negative_rhs=-2)
    with pytest.raises(ValueError):verify_dual(A,2,bad)


def test_mixed_denominator_recovery_returns_only_an_exact_canceling_certificate():
    A=np.asarray([[1,0,0],[1,0,1]],dtype=np.int64)
    found=recover_dual(A,2,np.asarray([0.,-1/1543]),np.asarray([1/1543,0.]),1/1543)
    assert found and verify_dual(A,2,found[0])['negative_rhs']<0
