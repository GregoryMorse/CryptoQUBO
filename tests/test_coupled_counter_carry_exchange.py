import numpy as np
import pytest
from pysat.solvers import Solver
from scripts.export_current_affine_root_problem import root_problem
from scripts.search_coupled_counter_carry_exchange import build_counter_master,verify_counter_point,add_counter_rows,restore_counter_master


def toy():
    words=list(range(128));A,minor,N,C=root_problem(words,7);minor=np.asarray(minor)
    form=np.asarray([0,1,1,1,1,1,1,1]);S=A@form;h=(S//2%2)^(S//4)
    return A,minor,N,C,form,np.column_stack((h,h,h))


def test_counter_BDD_accepts_full_count_and_rejects_wrong_phase():
    A,minor,N,C,form,old=toy();bdd,axes=build_counter_master(A,C,old);values=(A@form)[minor]
    point=[3*j+t+1 if int(v)>>t&1 else -(3*j+t+1)for j,v in enumerate(values)for t in range(3)]
    point.extend(axes['selector_variables']);point.extend(-j for j in axes['phase_variables'])
    with Solver(name='m22',bootstrap_with=bdd.clauses)as solver:
        assert solver.solve(assumptions=point)
        wrong=[-j if j==-axes['phase_variables'][0]else j for j in point]
        assert not solver.solve(assumptions=wrong)


def test_counter_point_checks_all_care_range_and_both_output_bits():
    A,minor,N,C,form,old=toy();values=(A@form)[minor];phase=np.zeros(len(form),dtype=np.int64)
    coeff,S,u,v=verify_counter_point(A,C,N,minor,old,values,phase,np.ones(3,dtype=np.int64))
    assert np.array_equal(coeff,form)and np.array_equal(u^v,old[:,0])
    with pytest.raises(ValueError):verify_counter_point(A,C,N,minor,old,values,phase,np.asarray([1,1,0]))
    wrong=phase.copy();wrong[0]=1
    with pytest.raises(ValueError):verify_counter_point(A,C,N,minor,old,values,wrong,np.ones(3,dtype=np.int64))
    wrong=values.copy();wrong[1]=7
    with pytest.raises(ValueError):verify_counter_point(A,C,N,minor,old,wrong,phase,np.ones(3,dtype=np.int64))


def test_lazy_row_addition_removes_an_out_of_range_counter_exactly():
    A,minor,N,C,form,old=toy();bdd,axes=build_counter_master(A,C,old,rows=[0])
    bad_form=np.asarray([0,7,1,0,0,0,0,0]);values=(A@bad_form)[minor]
    point=[3*j+t+1 if int(v)>>t&1 else -(3*j+t+1)for j,v in enumerate(values)for t in range(3)]
    point.extend(axes['selector_variables']);point.extend(-j for j in axes['phase_variables'])
    with Solver(name='m22',bootstrap_with=bdd.clauses)as solver:
        assert solver.solve(assumptions=point)
        before=len(bdd.clauses);add_counter_rows(bdd,axes,A,C,old,[3]);solver.append_formula(bdd.clauses[before:])
        assert not solver.solve(assumptions=point)


def test_vectorized_affine_reducer_matches_exact_truth_reduction():
    from scripts.search_short_count_counter_exchanges import PackedAffineReducer
    from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
    from scripts.mine_conditioned_facet_carry_coordinates import bit_column
    A,minor,N,C,form,old=toy();rng=np.random.default_rng(1008)
    columns=rng.integers(0,2,size=(len(A),100),dtype=np.uint8);packed=PackedAffineReducer(A).reduce(columns)
    span=BinarySpan(bit_column(A[:,j])for j in range(A.shape[1]))
    for j,row in enumerate(packed):
        assert int.from_bytes(row.tobytes(),'little')==span.reduce(bit_column(columns[:,j]))[0]


def test_checkpoint_restores_identical_CNF_without_losing_old_rows():
    A,minor,N,C,form,old=toy();bdd,axes=build_counter_master(A,C,old,rows=[0,1,2])
    add_counter_rows(bdd,axes,A,C,old,[3,4]);add_counter_rows(bdd,axes,A,C,old,[7,8])
    restored,other,active=restore_counter_master(A,C,old,[[0,1,2],[3,4],[7,8]])
    assert restored.clauses==bdd.clauses and other==axes and restored.next_id==bdd.next_id
    assert active=={0,1,2,3,4,7,8}
    with pytest.raises(ValueError):restore_counter_master(A,C,old,[[0,1],[1,2]])


def test_exact_affine_phase_elimination_preserves_the_counter_family():
    A,minor,N,C=root_problem(list(range(8)),3);minor=np.asarray(minor)
    h=(A[:,1:].sum(axis=1)//2)%2;old=np.column_stack((h,h,h))
    original,old_axes=build_counter_master(A,C,old)
    projected,new_axes=build_counter_master(A,C,old,project_phase=True,minor=minor)
    assert len(old_axes['phase_variables'])==4 and not new_axes['phase_variables']
    rng=np.random.default_rng(1011)
    with Solver(name='m22',bootstrap_with=original.clauses)as left,Solver(name='m22',bootstrap_with=projected.clauses)as right:
        for values in[np.asarray([0,1,1,1]),*rng.integers(0,8,size=(200,4))]:
            values=values.copy();values[0]%=4
            point=[3*j+t+1 if int(v)>>t&1 else -(3*j+t+1)for j,v in enumerate(values)for t in range(3)]
            assert left.solve(assumptions=point+old_axes['selector_variables'])==right.solve(assumptions=point+new_axes['selector_variables'])


def test_two_counters_can_match_a_joint_parity_without_individual_matches():
    from scripts.search_short_count_counter_exchanges import paired_counter_phase
    A,minor,N,C,form,_=toy();minor=np.asarray(minor)
    a=np.asarray([0,1,1,1,1,1,0,0]);b=np.asarray([0,0,0,0,1,1,1,1])
    S=A@a;T=A@b;h=((S//2)&1)^((S//4)&1)^((T//2)&1)^((T//4)&1)
    old=np.column_stack([h]*5)
    assert not np.any(paired_counter_phase(A,N,minor,old,[a,b],31))
    with pytest.raises(ValueError):paired_counter_phase(A,N,minor,old,[a,a],31)
