import itertools
import numpy as np
from scripts.probe_history_counter_retirement import verify_point,recover_strip_proof
from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas


def test_retired_majority_and_upper_boolean_coordinate_fit_one_coupled_count():
    R=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=4)],dtype=np.int64)
    u=(R[:,1:4].sum(axis=1)>=2).astype(np.int64);H=R[:,4]
    assert verify_point(R,[0,1,1,1,4],u,H)
    assert not verify_point(R,[0,1,1,1,3],u,H)


def test_fixed_two_output_strip_exclusion_is_exact_not_numerical():
    B=np.ones((2,1),dtype=np.int64);labels=np.asarray([0,4]);ray=np.asarray([0,-1,-1,0],dtype=float)
    proof=recover_strip_proof(B,labels,ray)
    assert proof is not None
    F=np.vstack([B,-B]);rhs=np.r_[labels,-labels-1]
    assert verify_integer_farkas(F[proof['rows']],rhs[proof['rows']],len(proof['rows']),proof['weights'])
