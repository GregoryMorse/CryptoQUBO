import numpy as np
from compiler.local_function_scope import small_module_fit,lazy_module_fit,function_scope
from compiler.dyadic_affine_cell_fit import prepare
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def test_nonunit_module_fits_and_annihilator_witnesses_match_independent_Howell():
    rng=np.random.default_rng(9511)
    for m in(4,8,16,64):
        for case in range(12):
            A=rng.integers(0,m,size=(7,5),dtype=np.int64);T=rng.integers(0,m,size=(7,2),dtype=np.int64)
            if case%3==0:A=A*2%m;T=A@rng.integers(0,m,size=(5,2),dtype=np.int64)%m
            result=small_module_fit(A,T,m)
            reference=[solve_power_of_two_modular_linear_system(A.tolist(),T[:,j].tolist(),m)for j in range(2)]
            assert(result['status']=='exact_module_membership')==all(s is not None for s in reference)
            if result['status']=='exact_module_nonmembership':
                w=np.asarray(result['annihilator']);assert not np.any(w@A%m)and np.any(w@T%m)
            else:assert not np.any((A@np.asarray(result['coefficients'])-T)%m)


def test_locality_is_about_any_truth_function_not_a_selected_gate_alphabet():
    bits=np.asarray([[(w>>i)&1 for i in range(5)]for w in range(32)],dtype=np.int64)
    A=np.column_stack((np.ones(32,dtype=np.int64),bits));T=np.column_stack((8*bits[:,0]*bits[:,1]*bits[:,2],bits[:,4]))
    P=prepare(A,T,64)
    good=function_scope(P,bits[:,:4]);bad=function_scope(P,bits[:,[0,1,3,4]])
    assert good['status']=='exact_module_membership'and good['all_source_equations_checked']
    assert bad['status']=='exact_module_nonmembership'
    assert bad['nonlinear_function_basis_columns']==11


def test_lazy_row_generation_rejects_a_late_real_counterexample_without_rank_shortcuts():
    A=np.zeros((100,3),dtype=np.int64);A[:,0]=1;A[:,1]=np.arange(100)%2;A[:,2]=2*(np.arange(100)%3)
    T=A@np.asarray([[1,2],[3,4],[5,6]],dtype=np.int64)%32;T[57,0]^=1
    result=lazy_module_fit(A,T,32)
    assert result['status']=='exact_module_nonmembership'and result['iterations']>1


def test_five_literal_nonlinear_basis_keeps_the_degree_five_term():
    words=np.arange(32,dtype=np.int64);bits=words[:,None]>>np.arange(5)&1
    A=np.column_stack((np.ones(32,dtype=np.int64),bits));T=np.column_stack((8*np.prod(bits,axis=1),bits[:,4]))
    P=prepare(A,T,64)
    assert function_scope(P,bits)['status']=='exact_module_membership'
    assert function_scope(P,bits[:,:4])['status']=='exact_module_nonmembership'


def test_dyadic_row_span_inclusion_matches_all_small_combinations():
    from itertools import product
    from compiler.local_function_scope import dyadic_row_span_inclusion
    import numpy as np

    rng=np.random.default_rng(2578)
    for modulus in (2,4,8):
        queries=np.asarray(list(product(range(modulus),repeat=3)))
        for _ in range(8):
            rows=rng.integers(-modulus,modulus,size=(3,3))
            if _%2:rows*=2  # Non-unit pivots must not become field pivots.
            multipliers=np.asarray(list(product(range(modulus),repeat=3)))
            span=set(map(tuple,multipliers@rows%modulus))
            assert list(dyadic_row_span_inclusion(rows,queries,modulus))==[
                tuple(row) in span for row in queries]
