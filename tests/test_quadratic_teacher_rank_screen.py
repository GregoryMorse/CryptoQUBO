import numpy as np
from scripts.polish_streaming_fixed_leaf import features
from scripts.quadratic_teacher_rank_screen import modular_rank_certificate,verify_rank_minor,parent_upper_bound,screen_teacher


def test_modular_minor_proves_rank_without_turning_rank_deficiency_into_a_certificate():
    A=np.asarray([[1,0,1],[0,1,1],[1,1,2],[2,1,3]])
    p=modular_rank_certificate(A);assert p['rank']==2 and verify_rank_minor(A,p)==2


def test_full_relative_rank_rejects_six_input_parity_but_does_not_reject_a_real_AND_cell():
    upper=parent_upper_bound(tuple(range(32)),5,2)
    assert upper['parent_quadratic_rank']==16 and upper['parent_affine_rank']==6 and upper['total_quadratic_rank']==29
    parity=[w|((w.bit_count()&1)<<6)for w in range(64)]
    result=screen_teacher(parity,7,upper)
    assert result['status']=='exact_full_relative_rank_teacher_infeasible'
    _,Z=features(parity,7);assert verify_rank_minor(Z,result['rank_minor'])==29
    AND=[w|((w&1 and w>>1&1)<<6)for w in range(64)]
    assert screen_teacher(AND,7,upper)['status']=='rank_screen_inconclusive_NOT_feasible'


def test_an_upper_bound_cannot_be_applied_to_teacher_rows_outside_its_parent_domain():
    import pytest
    upper=parent_upper_bound((0,1,2,4),3,2)
    teacher=[w|(u<<3)for w in (0,1,2,4)for u in(0,1)]
    teacher[0]=3
    with pytest.raises(ValueError,match='actual parent'):screen_teacher(teacher,5,upper)
