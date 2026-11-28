import numpy as np
from scripts.probe_ten_input_joint_relation_cells import joint_difference_possible


def test_joint_screen_accepts_a_real_carry_AND_parity_counter_not_only_DAG_thresholds():
    B=np.asarray([[w>>i&1 for i in range(3)]for w in range(8)],dtype=np.int64)
    S=B.sum(axis=1);carry=S//2;parity=S%2
    # (S-parity-2*carry)^2 is a globally nonnegative exact quadratic.
    # Parity alone is not threshold; the shared output coupling is crucial.
    possible,status=joint_difference_possible(B,carry+2*parity)
    assert possible and status==0


def test_joint_screen_rejects_parity_with_a_constant_second_output():
    B=np.asarray([[w>>i&1 for i in range(3)]for w in range(8)],dtype=np.int64)
    possible,status=joint_difference_possible(B,B.sum(axis=1)%2)
    assert not possible and status==2
