import itertools
import numpy as np
import pytest
from scripts.search_port_root_master import exact_root_bounds,master_matrix,replay_box_farkas,recover_box_farkas,solve_pivot


def control():
    row=(1,1,-1);words=[w for w in range(8) if sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1)]
    return dict(width=3,modulus=16,left_weights=(2,2,4),right_weights=(0,6,8),left_offset=1,right_offset=1,selected=words)


def test_inverse_minor_bounds_contain_every_small_integer_Boolean_root():
    case=control();S,bounds,proof=exact_root_bounds(case)
    assert proof['all_integer_affine_Boolean_roots_on_this_antipodal_teacher_are_bounded']
    for row in itertools.product(range(-3,4),repeat=3):
        if max(map(abs,S@np.asarray(row)))<=1:
            assert all(abs(v)<=b for v,b in zip(row,bounds))


def test_integer_box_Farkas_proof_checks_bound_terms_exactly():
    A=np.array([[1]],dtype=np.int64);b=np.array([-1],dtype=np.int64)
    proof=recover_box_farkas(A,b,[0],[1],[1.0])
    assert replay_box_farkas(A,b,[0],[1],proof)['positive_gap']>0
    with pytest.raises(ValueError):replay_box_farkas(A,np.array([1]),[0],[1],proof)


def test_retirement_master_allows_decoder_zero_choice_and_requires_a_retirement():
    case=control();case['right_weights']=(0,0,8)
    S,bounds,_=exact_root_bounds(case)
    old=master_matrix(case,S,bounds,0,12)
    new=master_matrix(case,S,bounds,0,11,minimum_retired=1)
    assert not any(v==0 for v in old[-1]) and any(v==0 for v in new[-1])
    assert list(new[0][-1])==[-int(v==0) for v in new[-1]]+[0]
    assert int(new[1][-1])==-1


def test_integer_root_master_finds_COPY_port_saving_in_small_exact_control():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}):pass
    except gp.GurobiError:pytest.skip('licensed native solver required')
    case=control();S,bounds,_=exact_root_bounds(case)
    result=solve_pivot(case,S,bounds,0,maximum_counted=12,seconds=10)
    assert result['status']=='verified_Boolean_root_geometry_NOT_full_QUBO_audit'
    assert result['cases'][0]['target_counted_variables']<=12
