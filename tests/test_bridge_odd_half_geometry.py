from itertools import product
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.bridge_odd_half_geometry import subset_cnf, solve, check, fingerprint


def cube(n):
    return np.asarray([[word >> j & 1 for j in range(n)] for word in range(1 << n)], dtype=np.int64)


@pytest.mark.parametrize('require_nonconstant', [False, True])
def test_every_tiny_parameter_assignment_matches_the_integer_predicate(require_nonconstant):
    B = cube(2)
    old = np.column_stack((B[:,0]*B[:,1], B[:,0], B[:,1]))
    clauses, _ = subset_cnf(B, old, list(range(4)), require_nonconstant=require_nonconstant)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        for bits in product((0,1), repeat=9):
            low, phase, selected = list(bits[:3]), list(bits[3:6]), [j for j in range(3) if bits[6+j]]
            expected = False
            if len(selected) >= 3:
                expected = check(B, old, low, phase, selected, require_nonconstant=require_nonconstant)[0]
            assumptions = [(j+1)*(1 if v else -1) for j,v in enumerate(bits)]
            assert solver.solve(assumptions=assumptions) == expected


def test_signed_integer_digit_identity_and_actual_bridge_controls():
    B = cube(6)
    A = np.column_stack((np.ones(len(B),dtype=np.int64),B))
    rng = np.random.default_rng(2126)
    for _ in range(50):
        form = rng.integers(-4,5,size=7)
        values = A @ form
        low = form % 2
        C = B @ low[1:]
        odd = values % 2 == 1
        predicted = ((C//2) + A @ (form//2)) % 2
        assert np.array_equal((values[odd]//2)%2, predicted[odd])
    for form in ([0,1,1,1,1,1,1], [3,-1,1,-1,1,-1,1]):
        values = A @ np.asarray(form)
        target = ((2<=values)&(values<=4)).astype(np.int64)
        old = np.column_stack((target,target,target))
        low = list(map(int,np.asarray(form)%2))
        phase = list(map(int,(np.asarray(form)//2)%2))
        assert check(B,old,low,phase,[0,1,2])[0]
        clauses,_ = subset_cnf(B,old,list(range(len(B))))
        params = [*low,*phase,1,1,1]
        with Solver(name='m22',bootstrap_with=clauses) as solver:
            assert solver.solve(assumptions=[(j+1)*(1 if v else -1)for j,v in enumerate(params)])


def test_lazy_search_positive_is_independently_checked_on_all_care():
    B = cube(6)
    target = ((B.sum(axis=1)>=2)&(B.sum(axis=1)<=4)).astype(np.int64)
    old = np.column_stack((target,target,target))
    result = solve(B,old,seconds=5)
    assert result['low_parity'] is not None, result['status']
    assert check(B,old,result['low_parity'],result['phase'],result['selected'])[0]
    clauses,variables = subset_cnf(B,old,result['encoded_row_indices_in_order'])
    assert variables == result['CNF_variables'] and len(clauses) == result['CNF_clauses']


def test_continuation_rebuilds_the_exact_source_subset_and_rejects_corruption():
    B=cube(6)
    target=((B.sum(axis=1)>=2)&(B.sum(axis=1)<=4)).astype(np.int64)
    old=np.column_stack((target,target,target))
    rows=[0,1,7]
    clauses,variables=subset_cnf(B,old,rows)
    saved=dict(status='odd_half_geometry_budget_NOT_infeasibility',model_fingerprint=fingerprint(B,old,True),
               encoded_row_indices_in_order=rows,CNF_variables=variables,CNF_clauses=len(clauses))
    result=solve(B,old,seconds=5,resume=saved)
    assert result['source_CNF_rebuilt_exactly']and result['initial_source_rows_reused']==3
    assert not result['CDCL_learned_clauses_restored']
    with pytest.raises(ValueError,match='source-bound'):
        solve(B,old,resume=dict(saved,model_fingerprint='wrong-source'))
    with pytest.raises(ValueError,match='CNF did not reconstruct'):
        solve(B,old,resume=dict(saved,CNF_clauses=len(clauses)+1))


def test_an_explicit_height_exclusion_blocks_only_the_low_subset_not_a_fake_global_claim():
    B=cube(2)
    old=np.zeros((4,3),dtype=np.int64)
    record=dict(low_parity=[0,1,1],selected=[0,1,2])
    clauses,_=subset_cnf(B,old,[],excluded_low_subsets=[record])
    with Solver(name='m22',bootstrap_with=clauses)as solver:
        assert not solver.solve(assumptions=[-1,2,3,7,8,9])
        assert solver.solve(assumptions=[1,2,3,7,8,9])
