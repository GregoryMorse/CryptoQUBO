from itertools import product
import numpy as np
import pytest
from compiler.dyadic_coordinate_windows import batch_dyadic_two_column_span
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


@pytest.mark.parametrize('modulus,rows',[(2,3),(4,2)])
def test_ring_span_matches_every_matrix_target_and_input_assignment(modulus,rows):
    vectors=np.asarray(list(product(range(modulus),repeat=rows)),dtype=np.int64)
    A=np.repeat(vectors,len(vectors),axis=0);B=np.tile(vectors,(len(vectors),1))
    inputs=np.asarray(list(product(range(modulus),repeat=2)),dtype=np.int64)
    images=[{tuple(v)for v in (np.column_stack((a,b))@inputs.T%modulus).T}for a,b in zip(A,B)]
    for target in vectors:
        passed,pivots=batch_dyadic_two_column_span(A,B,target[:,None],modulus)
        assert passed.tolist()==[tuple(target)in image for image in images]
        assert np.all(pivots[:,0]<=pivots[:,1])


def test_nonunit_and_zero_pivots_match_independent_Howell_solver():
    rng=np.random.default_rng(20261028)
    for modulus in(8,16,64):
        A=rng.integers(0,modulus,size=(100,4));B=rng.integers(0,modulus,size=(100,4))
        A[:10]=0;B[:10]=0;A[10:30]=2*(A[10:30]//2);B[10:30]=4*(B[10:30]//4)
        T=rng.integers(0,modulus,size=(4,2))
        for wanted in(T,np.zeros_like(T),np.column_stack((A[30],B[30]))):
            passed,_=batch_dyadic_two_column_span(A,B,wanted,modulus)
            for i,(a,b)in enumerate(zip(A,B)):
                matrix=np.column_stack((a,b)).tolist()
                exact=all(solve_power_of_two_modular_linear_system(matrix,t.tolist(),modulus)is not None for t in wanted.T)
                assert bool(passed[i])==exact


def test_explicit_medium_profile_matches_independent_modular_solves():
    from compiler.dyadic_coordinate_windows import batch_medium_dyadic_two_column_span
    rng=np.random.default_rng(2528)
    for m in(2,8,64):
        A=rng.integers(0,m,size=(12,19));B=rng.integers(0,m,size=(12,19))
        for T in(rng.integers(0,m,size=(19,2)),np.column_stack((A[0],B[0]))):
            got,_=batch_medium_dyadic_two_column_span(A,B,T,m)
            for i in range(12):
                expected=all(solve_power_of_two_modular_linear_system(np.column_stack((A[i],B[i])).tolist(),
                    T[:,j].tolist(),m)is not None for j in range(2))
                assert bool(got[i])==expected


def test_ring_span_rejects_the_false_field_division_and_noninteger_inputs():
    A=np.array([[2,0],[0,0],[2,0]]);B=np.array([[0,2],[0,0],[0,0]])
    passed,_=batch_dyadic_two_column_span(A,B,np.array([[1],[0]]),8)
    assert not passed.any()
    with pytest.raises(ValueError):batch_dyadic_two_column_span(A.astype(float),B,np.zeros((2,1),dtype=int),8)


def test_dyadic_window_recovers_a_scaled_parity_quotient_and_rejects_tampering(tmp_path):
    import copy
    from scripts.probe_dyadic_coordinate_windows import run,replay
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    result=run(8,tmp_path/'windows.json',parent=parent,seconds=5,maximum=4,per_window=4)
    assert result['independent_replay']['integer_positive_windows_replayed']>=1
    assert min(r['candidate']['variables']for r in result['records']if r.get('candidate'))==2
    changed=copy.deepcopy(result);changed['window_inventory'][0]['chart']['left_offset']^=1
    with pytest.raises(ValueError,match='inventory'):replay(changed)


def test_zero_window_quota_keeps_every_eligible_bounded_dictionary_hit():
    from scripts.probe_dyadic_coordinate_windows import compile_windows,dictionary,chart_key
    parent=dict(modulus=8,target=1,variables=3,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],coefficients=[0]*7)
    data=dictionary(parent)
    full,stats=compile_windows(parent,data,per_window=0)
    capped,_=compile_windows(parent,data,per_window=1)
    assert stats['all_eligible_hits_processed_within_bounded_dictionary']
    assert stats['quota_stops']==0
    assert {chart_key(r['chart'])for r in capped}<={chart_key(r['chart'])for r in full}
