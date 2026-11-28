from compiler.local_quadratic_separator import feature_cube,separate_local_relation
import numpy as np


def test_seven_bit_partial_and_oracle_matches_allowed_zero_fibers():
    required=sum(1<<x for x in range(128) if (x>>6)==int((x&3)==3) and not x&32)
    forbidden=sum(1<<x for x in range(128) if (x>>6)!=int((x&3)==3))
    result=separate_local_relation(7,required,forbidden)
    assert result['status']=='verified'
    assert not (result['zero_truth_mask']&forbidden)
    assert result['zero_truth_mask']&required==required


def test_seven_bit_xor_dual_certificate_replays_exactly():
    required=sum(1<<x for x in range(128) if (x>>6)==((x&3).bit_count()&1))
    result=separate_local_relation(7,required,((1<<128)-1)^required)
    assert result['status']=='exact_zero_implication'
    y=np.array([result['certificate'].get(str(i),0) for i in range(128)],dtype=object)
    assert not np.any(y@feature_cube(7))
    assert result['contradicting_positive_points']


def test_care_restriction_actually_opens_a_strictly_new_quadratic_region():
    even=sum(1<<x for x in range(8) if x.bit_count()%2==0)
    odd=1<<1
    assert separate_local_relation(3,even,odd)['status']=='exact_zero_implication'
    relaxed=separate_local_relation(3,even,odd,nonnegative_on=even|odd)
    assert relaxed['status']=='verified' and relaxed['minimum_cell_energy']<0
