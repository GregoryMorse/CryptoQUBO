from itertools import product
import numpy as np
from scripts.recover_dyadic_zero_lattice import binary_congruence_lattice,full_denominator_two_kernel,exact_determinant,verify_cached_basis


def test_congruence_basis_covers_every_small_integer_solution_not_only_even_vectors():
    A=np.asarray([[1,1,0],[0,1,1]])
    H,proof=binary_congruence_lattice(A)
    assert proof['triangular_lattice_index']==4
    assert np.all((A@H.T)%2==0)
    # Every valid parity vector is represented;2e_i are also in the lattice,
    # so this proves the small control's full Z lattice,not a rational span.
    classes={tuple((np.asarray(c)@H)%2)for c in product(range(2),repeat=3)}
    assert classes=={z for z in product(range(2),repeat=3)if np.all((A@z)%2==0)}


def test_denominator_two_zero_kernel_keeps_odd_free_coefficient_combinations():
    Z=np.asarray([[2,1,1]],dtype=np.int64)
    B,proof=full_denominator_two_kernel(Z)
    assert proof['full_integer_kernel']and np.all(Z@B.T==0)
    import sympy as sp
    for q in product(range(-2,3),repeat=3):
        if sum(a*b for a,b in zip(Z[0],q)):continue
        coordinates=sp.Matrix(B.T.tolist()).gauss_jordan_solve(sp.Matrix(q))[0]
        assert all(v.q==1 for v in coordinates)


def test_exact_unimodularity_check_has_a_nonflint_fallback(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules,'flint',None)
    assert exact_determinant([[1,3,0],[0,1,4],[0,0,1]])==1
    assert exact_determinant([[2,0],[0,1]])==2


def test_cache_equal_rational_span_is_not_mistaken_for_a_full_integer_lattice():
    import pytest
    Z=np.asarray([[2,1,1]],dtype=np.int64);B,proof=full_denominator_two_kernel(Z)
    free=proof['native_free_columns'];index=proof['congruence']['triangular_lattice_index']
    C,volume=verify_cached_basis(B.tolist(),Z,free,index)
    assert np.array_equal(C,B)and volume==index
    with pytest.raises(ValueError,match='proper sublattice'):verify_cached_basis((2*B).tolist(),Z,free,index)
    bad=B.tolist();bad[0][0]=.5
    with pytest.raises(ValueError,match='exact integer'):verify_cached_basis(bad,Z,free,index)


def test_denominator_four_lift_preserves_every_integer_solution():
    import sympy as sp
    from scripts.recover_dyadic_zero_lattice import full_dyadic_kernel
    Z=np.asarray([[4,1,1]],dtype=np.int64);B,proof=full_dyadic_kernel(Z)
    assert proof['exact_zero_parameterization']['rref_denominator']==4
    assert len(proof['congruence']['binary_lift_levels'])==2
    assert proof['congruence']['triangular_lattice_index']==4
    for q in product(range(-3,4),repeat=3):
        if sum(a*b for a,b in zip(Z[0],q)):continue
        coordinates=sp.Matrix(B.T.tolist()).gauss_jordan_solve(sp.Matrix(q))[0]
        assert all(v.q==1 for v in coordinates)


def test_mixed_prime_lifting_keeps_the_full_integer_kernel_for6_and18():
    import sympy as sp
    from scripts.recover_dyadic_zero_lattice import full_smooth_kernel
    for denominator in (6,18):
        Z=np.asarray([[6,1,1]]if denominator==6 else [[6,1,1,0],[0,3,0,1]],dtype=np.int64)
        B,proof=full_smooth_kernel(Z)
        assert proof['congruence']['triangular_lattice_index']==denominator
        for q in product(range(-3,4),repeat=Z.shape[1]):
            if np.any(Z@q):continue
            coordinates=sp.Matrix(B.T.tolist()).gauss_jordan_solve(sp.Matrix(q))[0]
            assert all(v.q==1 for v in coordinates)
