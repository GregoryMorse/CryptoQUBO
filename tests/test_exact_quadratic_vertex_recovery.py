import numpy as np
import pytest
from compiler.exact_quadratic_vertex_recovery import independent_rows,recover


def test_modular_minor_recovery_handles_denominator_above_old1024_scan():
    # An integer active matrix with a unique rational point, denominator1031.
    # The implementation accepts bounded integral feature cones, not just
    # native-cube features; actual callers supply the original0/1quadratics.
    F=np.asarray([[1031,0],[0,1],[1,0]],dtype=np.int64);b=np.asarray([1,0,0],dtype=np.int64)
    r=recover(F,b,[],[1/1031,0],active_words=[0,1])
    assert r['coefficients']==(1,0) and r['exact_vertex_denominator']==1031


def test_exact_cone_check_rejects_a_numerical_tight_row_guess_that_is_wrong():
    F=np.asarray([[1,0],[0,1],[1,1]],dtype=np.int8);b=np.asarray([1,1,3],dtype=np.int8)
    r=recover(F,b,[],[1.,1.],active_words=[0,1])
    assert r['coefficients'] is None
    assert r['attempts'][-1]['exact_full_original_cube_minimum_margin']<0


def test_medium_vertex_row_profile_is_explicit():
    assert independent_rows(np.asarray([[1,0],[1,1],[0,1]],dtype=np.int8))==[0,1]
    with pytest.raises(ValueError):independent_rows(np.zeros((2,161),dtype=np.int8))


def test_minimax_norm_ties_complete_an_otherwise_underdetermined_vertex():
    F=np.asarray([[1,1]],dtype=np.int8);b=np.asarray([1],dtype=np.int8)
    assert recover(F,b,[],[.5,.5])['coefficients'] is None
    r=recover(F,b,[],[.5,.5],extra_equations=[([1,-1],0)])
    assert r['coefficients']==(1,1) and r['exact_vertex_denominator']==2
