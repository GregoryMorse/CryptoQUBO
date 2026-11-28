from itertools import product
import numpy as np
from compiler.dyadic_affine_cell_fit import prepare,fit
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def test_exact_one_column_fit_includes_nonunit_and_zero_multipliers():
    B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);A=np.column_stack((np.ones(8,dtype=int),B))
    F=np.column_stack((B[:,0]*B[:,1],B[:,1]*B[:,2],B[:,0]^B[:,1]))
    T=np.column_stack(((1+2*B[:,0]+4*F[:,0])%8,(3+6*B[:,2])%8))
    answers=fit(prepare(A,T,8),F)
    assert any(r['column']==0 and r['new_column_coefficients']==[4,0]for r in answers)
    assert all(r['column']!=1 for r in answers)


def test_batched_membership_matches_full_independent_Howell_systems():
    rng=np.random.default_rng(2524);B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64)
    A=np.column_stack((np.ones(8,dtype=int),B))
    for m in(4,8,16):
        F=rng.integers(0,2,size=(8,20));T=rng.integers(0,m,size=(8,2))
        # Include a feasible target and arbitrary infeasible targets.
        for wanted in(T,(A@rng.integers(0,m,size=(4,2))+F[:,0,None]*np.array([[m//2,2]]))%m):
            got={r['column']for r in fit(prepare(A,wanted,m),F)}
            expected={j for j in range(F.shape[1])if all(solve_power_of_two_modular_linear_system(
                np.column_stack((A,F[:,j])).tolist(),wanted[:,k].tolist(),m)is not None for k in range(2))}
            assert got==expected
