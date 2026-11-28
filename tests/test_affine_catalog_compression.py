import numpy as np
from scipy.optimize import linprog

from scripts.compress_catalog_affine_ports import cube_bits,energy,shortest_guard
from scripts.polish_affine_guard_family import tight_profiles
from scripts.polish_reduced_shared_chart import exact_dual_bound


def test_small_cube_guard_is_exact_after_out_of_domain_substitution():
    # E=x_0, with x_0=a+b-1. Raw substitution is negative at a=b=0.
    E,_,guard = shortest_guard({(0,):1},3,0,-1,{1:1,2:1})
    assert guard==1
    np.testing.assert_array_equal(energy(E,cube_bits(2)),[1,0,0,1])


def test_guard_profile_grouping_preserves_tightest_constraint():
    E = np.array([[7,0,-1],[2,0,-1],[5,0,3],[4,0,3],[-2,2,0]],dtype=np.int64)
    out = tight_profiles(E)
    assert {tuple(r) for r in out}=={(2,0,-1),(4,0,3),(-2,2,0)}


def test_phase_i_dual_is_replayed_as_an_integer_bound():
    # A required positive row matches a forced zero in this feature set.
    X = np.array([[1,0],[1,1],[1,0]],dtype=np.int64)
    zero,rest = np.array([0]),np.array([1,2])
    required = np.ones(len(rest),dtype=np.int64)
    L = linprog([0,0,-1],A_ub=np.c_[-X[rest],required],b_ub=[0,0],
                A_eq=[[1,0,0]],b_eq=[0],bounds=[(-1,1),(-1,1),(None,None)],method='highs')
    cert = exact_dual_bound(L,1,X,rest,zero,required)
    assert cert['gap_upper_numerator']==0
    assert cert['gap_upper_denominator']>0
    assert all(v>=0 for _,v in cert['inequality_multipliers'])
