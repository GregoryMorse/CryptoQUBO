import numpy as np

from scripts.probe_conditioned_parent_quadratic_lift import (
    forced_zero_rows,recover_integer_farkas,verify_integer_farkas,minimum_parent_multiplier)


def test_singletons_map_compact_valid_indices_back_to_conditional_rows():
    assert forced_zero_rows(np.array([False,True,False,True,True]),
                            {'a':[0,2],'b':[1]}).tolist() == [3]


def test_farkas_recovery_verifies_sign_annihilation_and_strict_contradiction():
    matrix = np.array([[1,0],[1,0]],dtype=np.int8)
    rhs = np.array([1,0])
    proof = recover_integer_farkas(matrix,rhs,1,[-0.7,0.7])
    assert proof['weights'] == [[0,-1],[1,1]]
    assert proof['exact_right_hand_sum'] == -1
    assert verify_integer_farkas(matrix,rhs,1,[-1,1])
    assert not verify_integer_farkas(matrix,rhs,1,[1,-1])
    assert not verify_integer_farkas(matrix,rhs,1,[-1,2])
    assert recover_integer_farkas(matrix,np.array([0,0]),1,[-1,1]) is None


def test_parent_multiplier_is_exact_and_does_not_assume_child_nonnegative_outside_fiber():
    # Two bits encode residues 0/1 mod2. Parent zero only at 11. Child is
    # negative on invalid 00, but zero on 11. (1-a)+(1-b) repairs it.
    parent = (-1,-1,0,2)
    child = (2,0,0,-2)
    assert minimum_parent_multiplier(parent,child,(1,),2) == 3
