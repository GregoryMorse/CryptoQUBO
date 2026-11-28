import numpy as np
import pytest
gp=pytest.importorskip('gurobipy')
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_dyadic_smaller_digit_faces import energy_face_lp


def test_unfrozen_energy_faces_find_exact_equality_without_a_coefficient_cap():
    matrix=features(np.arange(4,dtype=np.uint64),2)[1].astype(np.int64)
    rhs=np.asarray([0,1,1,0]);groups=[np.asarray([0]),np.asarray([3])]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=energy_face_lp(matrix,rhs,groups,env,seconds=3,iterations=4)
    assert result['frozen_zero_equations']==0
    assert result['best']['covered_groups']==2
    energy=matrix @ result['best']['values']
    assert np.all(energy>=rhs-1e-7) and np.max(np.abs(energy[[0,3]]))<1e-7
    assert not result['global_infeasibility_proved']


def test_unfrozen_energy_faces_reject_invalid_groups_and_bad_initial_point():
    matrix=features(np.arange(4,dtype=np.uint64),2)[1].astype(np.int64)
    rhs=np.asarray([0,1,1,0])
    with pytest.raises(ValueError,match='correct-row'):
        energy_face_lp(matrix,rhs,[np.asarray([1])],None)
    with pytest.raises(ValueError,match='initial point'):
        energy_face_lp(matrix,rhs,[np.asarray([0])],None,initial=np.zeros(4))
