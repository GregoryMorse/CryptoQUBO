import time
import numpy as np
import pytest
from scripts.search_current_rank_root_carry import root_truth,close_roots
from scripts.expand_rank_aligned_root_pool import exact_affine_minor
from scripts.export_current_affine_root_problem import root_problem
from scripts.search_enumerated_root_gate_exchange import linear_hash,triangle_matches
from scripts.search_root_and_majority_exchange import exact_two_cell_join
from scripts.certify_affine_root_enumeration import root_cnf,replay_rup,explicit_empty_step
from scripts.probe_quaternary_affine_carry_cell import geometry_master


def test_affine_root_closure_adds_exact_existing_boolean_coordinate():
    # On this care, c is between a&b and a|b; a+b-c is a new free root.
    B=np.asarray([[0,0,0],[1,0,0],[1,0,1],[0,1,0],[0,1,1],[1,1,1]],dtype=np.int64)
    forms=[(0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))]
    roots,columns,audit=close_roots(forms,B,maximum=8,deadline=time.monotonic()+2)
    expected=sum(int(v)<<i for i,v in enumerate(B[:,0]+B[:,1]-B[:,2]))
    assert expected in columns
    assert audit['final']>3 and audit['all_new_roots_integer_replayed']
    for form,column in zip(roots,columns):assert root_truth(form,B)==(form,column)


def test_non_boolean_affine_pretender_is_rejected():
    B=np.asarray([[0,0],[1,0],[0,1],[1,1]],dtype=np.int64)
    with pytest.raises(ValueError):root_truth((0,(1,1)),B)
    with pytest.raises(ValueError):root_truth((0,(1.0,0)),B)


def test_signed_interval_root_closure_replays_every_new_form_and_budget():
    B=np.asarray([[0,0,0],[1,0,0],[1,0,1],[0,1,0],[0,1,1],[1,1,1]],dtype=np.int64)
    forms=[(0,(1,0,0)),(0,(0,1,0)),(0,(0,0,1))]
    roots,columns,audit=close_roots(forms,B,maximum=12,deadline=time.monotonic()+2,complemented=True)
    assert audit['complemented'] and audit['trials']>0
    for f,c in zip(roots,columns):assert root_truth(f,B)==(f,c)
    _,_,limited=close_roots(forms,B,maximum=12,deadline=time.monotonic()+2,complemented=True,maximum_trials=1)
    assert limited['trials']==1
    with pytest.raises(ValueError,match='finite root-closure'):
        close_roots(forms,B,maximum=12,deadline=time.monotonic()+2,maximum_trials=0)


def test_complement_normalization_preserves_literal_arithmetic():
    B=np.asarray([[0,0],[1,0],[0,1],[1,1]],dtype=np.int64)
    assert root_truth((1,(-1,0)),B)==root_truth((0,(1,0)),B)


def test_exact_affine_minor_covers_current_33_coordinate_frontier():
    words=[0,*(1<<i for i in range(33))]
    A,chosen,numerator,denominator=exact_affine_minor(words,33)
    assert len(chosen)==34 and denominator==1
    assert np.array_equal(numerator@A[list(chosen)],np.eye(34,dtype=np.int64))


def test_unimodular_root_recognition_bijection_on_complete_cube():
    A,chosen,inverse,C=root_problem(list(range(4)),2)
    found=[]
    for b in ((0,a,c)for a in(0,1)for c in(0,1)):
        truth=C@np.asarray(b)
        if np.all((truth==0)|(truth==1)):
            coefficients=inverse@np.asarray(b)
            assert np.array_equal(A@coefficients,truth)
            found.append(tuple(coefficients))
    assert set(found)=={(0,0,0),(0,1,0),(0,0,1)}


def test_vector_triangle_screen_is_exact_even_with_deliberate_hash_collisions():
    # These distinct complete cosets share the linear hash; the full equality
    # check must reject the false screen hit, not confuse it with a solution.
    collision=(1<<64)|(1<<13)
    assert collision and linear_hash(collision)==0
    values=[[0,7,11,19],[7,0,13,23],[11,13,0,29],[19,23,29,0]]
    target=7^11^13
    values[0][3]^=collision;values[3][0]=values[0][3]
    values[1][3]=values[3][1]=target^7^19
    wanted={target:(0,1)};expected={(i,j,k)for i,j,k in __import__('itertools').combinations(range(4),3)if values[i][j]^values[i][k]^values[j][k]in wanted}
    got=[];stats=None
    for indices,value in triangle_matches(values,wanted,deadline=time.monotonic()+2):
        if indices is None:stats=value
        else:got.append(indices)
    assert set(got)==expected and stats['complete']and stats['triples_examined']==4 and stats['false_hash_hits']>=1
    assert linear_hash(123^(1<<180))==linear_hash(123)^linear_hash(1<<180)


def test_two_cell_hash_join_matches_literal_exhaustive_search():
    from itertools import combinations
    raw=np.asarray([[0,7,11,19],[7,0,13,23],[11,13,0,29],[19,23,29,0]],dtype=np.uint64)
    pair=raw[:,:,None];wanted={int(raw[0,1]^raw[0,2]^raw[1,2]^raw[2,3]):7}
    best,info=exact_two_cell_join(pair,wanted,deadline=time.monotonic()+3)
    expected={(tuple(a),tuple(t),mask)for a in combinations(range(4),2)for t in combinations(range(4),3)for target,mask in wanted.items()
        if int(raw[a]^raw[t[0],t[1]]^raw[t[0],t[2]]^raw[t[1],t[2]])==target}
    actual={(tuple(c['and_indices']),tuple(c['majority_indices']),c['subset_mask'])for c in info['matches']}
    assert best is not None and info['complete']and expected==actual


def test_signed_range_BDD_is_exact_for_every_small_assignment():
    from pysat.solvers import Solver
    C=np.asarray([[1,0,0,0],[0,2,-1,1],[0,-1,2,-1],[0,0,1,0]],dtype=np.int64)
    bdd=root_cnf(C,[])
    with Solver(name='m22',bootstrap_with=bdd.clauses)as solver:
        for word in range(16):
            values=np.asarray([word>>i&1 for i in range(4)],dtype=np.int64);truth=C@values
            expected=not values[0]and bool(np.all((truth>=0)&(truth<=1)))
            assert solver.solve(assumptions=[i+1 if v else -i-1 for i,v in enumerate(values)])==expected


def test_quaternary_geometry_master_replays_all_coefficient_parities():
    from pysat.solvers import Solver
    clauses,_=geometry_master([1,2,4],[1,2,4],3)
    with Solver(name='m22',bootstrap_with=clauses)as solver:
        for a in range(8):
            for subset in range(8):
                bits=[a>>i&1 for i in range(3)];value=(bits[0]&bits[1])+2*(bits[0]&bits[2])+4*(bits[1]&bits[2])
                expected=subset.bit_count()>=2 and value==subset
                assumptions=[i+1 if a>>i&1 else -i-1 for i in range(3)]+[i+4 if subset>>i&1 else -i-4 for i in range(3)]
                assert solver.solve(assumptions=assumptions)==expected


def test_general_four_valued_affine_cell_is_globally_nonnegative():
    from compiler.affine_root_qubo import adjacent_root_penalty
    from sat_qubo.modular_qubo import qubo_energy
    # More general than a sum of three literals: the affine count can be
    # negative or >3 off care,where the penalty must STILL remain nonnegative.
    q=adjacent_root_penalty(1,(3,1,-2,-2))
    for word in range(16):
        bits=[word>>i&1 for i in range(4)];S=1+3*bits[0]+bits[1]-2*bits[2];energy=qubo_energy(q,bits)
        assert energy>=0
        assert (energy==0)==(0<=S<=3 and bits[3]==S//2)


def test_two_quaternary_geometry_outputs_include_exact_permutation_gauge():
    from pysat.solvers import Solver
    clauses,_=geometry_master([1],[1,1,1],2,outputs=2)
    with Solver(name='m22',bootstrap_with=clauses)as solver:
        for a in range(4):
            for b in range(4):
                for subset in range(8):
                    expected=(a<=b and subset==7 and ((a==3)^(b==3)))
                    values=[*(a>>i&1 for i in range(2)),*(b>>i&1 for i in range(2)),*(subset>>i&1 for i in range(3))]
                    assert solver.solve(assumptions=[i+1 if v else -i-1 for i,v in enumerate(values)])==expected


def test_root_completeness_proof_and_missing_root_counterexample():
    from pysat.solvers import Solver
    A,minor,N,C=root_problem(list(range(4)),2)
    roots=[(0,0,0),(0,1,0),(0,0,1)]
    excluded=[tuple(map(int,A[list(minor)]@np.asarray(row)))for row in roots]
    complete=root_cnf(C,excluded)
    with Solver(name='m22',bootstrap_with=complete.clauses)as solver:
        assert solver.solve()is False
    # A host solver may omit a tiny proof trace. Use the explicit derivation:
    # not b1 forces both b2 and not b2 from the zero/y exclusions; after b1,
    # the x exclusion forces b2 and the affine range rejects b1=b2=1.
    checked=replay_rup(complete.clauses,['2 0','0'],complete.next_id-1)
    assert checked['empty_clause_verified']
    partial=root_cnf(C,excluded[:-1])
    with Solver(name='m22',bootstrap_with=partial.clauses)as solver:
        assert solver.solve()
        model={abs(v):int(v>0)for v in solver.get_model()}
        assert tuple(N@np.asarray([model[j+1]for j in range(3)]))==roots[-1]


def test_nonconsequence_proof_step_is_rejected():
    with pytest.raises(ValueError):replay_rup([[1,2]],explicit_empty_step([]),2)
