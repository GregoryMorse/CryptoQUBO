import numpy as np
from scripts.search_dyadic_weighted_any_faces import valid_groups,choose_minimum_rows


def test_minimum_rows_preserve_one_valid_member_per_group():
    groups=[np.asarray([0,1]),np.asarray([2,3])]
    energy=np.asarray([2.,0.,1.,3.])
    assert list(choose_minimum_rows(energy,groups,np.random.default_rng(0)))==[1,2]


def test_exploration_preserves_zero_covered_groups():
    groups=[np.asarray([0,1]),np.asarray([2,3])]
    energy=np.asarray([2.,0.,1.,3.])
    selected=choose_minimum_rows(energy,groups,np.random.default_rng(0),explore=True)
    assert selected[0]==1 and selected[1] in (2,3)


def test_arithmetic_missing_group_rejected_before_LP():
    case=dict(groups={1:np.asarray([0,1]),3:np.asarray([2,3])})
    assert valid_groups(case,np.asarray([1,0,1,1])) is None
    assert [list(g) for g in valid_groups(case,np.asarray([1,0,1,0]))]==[[1],[3]]
