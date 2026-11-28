import numpy as np
from compiler.dyadic_readout_witness import negative_rows
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def test_three_row_witnesses_match_independent_full_and_restricted_Howell_solves():
    rng=np.random.default_rng(2538)
    for m in(2,4,8,16,64):
        for _ in range(35):
            A=rng.integers(0,m,size=11);B=rng.integers(0,m,size=11)
            if _%4==0:A=2*(A//2);B=2*(B//2)
            T=rng.integers(0,m,size=(11,2))if _%3 else np.column_stack((A,B))
            rows=negative_rows(A,B,T,m)
            expected=all(solve_power_of_two_modular_linear_system(np.column_stack((A,B)).tolist(),T[:,j].tolist(),m)is not None for j in range(2))
            assert (rows is None)==expected
            if rows is not None:
                assert len(rows)<=3
                assert any(solve_power_of_two_modular_linear_system(np.column_stack((A[rows],B[rows])).tolist(),
                    T[rows,j].tolist(),m)is None for j in range(2))
