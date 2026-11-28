import numpy as np
import pytest
from scripts.resume_offset_routed_integer import bounded_integer_point
from scripts.polish_streaming_fixed_leaf import features


@pytest.mark.parametrize('backend',['gurobi-nearest','gurobi-sparse','gurobi-feasible','z3-lia','z3-bv'])
def test_bounded_integer_backends_agree_on_unique_XOR_and_contradiction(backend):
    pytest.importorskip('gurobipy' if backend.startswith('gurobi-') else 'z3')
    _,F=features(np.arange(4,dtype=np.uint64),2);bounds=np.asarray([0,1,1,0],dtype=np.int8)
    zeroF=F[[0,3]]
    point,metadata=bounded_integer_point(F,bounds,zeroF,[.5,.5,-1,0],backend,3)
    assert point==(1,1,-2,0)
    assert np.all(F.astype(np.int64)@np.asarray(point)>=bounds)
    assert not metadata['exact_UNSAT_proved']
    bounds[0]=1
    point,metadata=bounded_integer_point(F,bounds,zeroF,[0,0,0,0],backend,3)
    assert point is None and not metadata['exact_UNSAT_proved']


def test_bitvector_sum_guard_is_enough_for_every_supported_row():
    for n in range(1,327):
        width=(4*n).bit_length()
        assert 4*n<1<<width
        assert 2*n+1<=4*n


def test_backend_budget_and_nonbinary_features_fail_closed():
    with pytest.raises(ValueError):bounded_integer_point([[2]],[0],[[1]],[0],'gurobi-nearest',1)
    with pytest.raises(ValueError):bounded_integer_point([[.5]],[0],[[1]],[0],'gurobi-nearest',1)
    with pytest.raises(ValueError):bounded_integer_point([[256]],[0],[[1]],[0],'gurobi-nearest',1)
    with pytest.raises(ValueError):bounded_integer_point([[1]],[.5],[[1]],[0],'gurobi-nearest',1)
    with pytest.raises(ValueError):bounded_integer_point([1],[0],[[1]],[0],'gurobi-nearest',1)
    with pytest.raises(ValueError):bounded_integer_point([[1]],[0],[[1]],[0],'z3-bv',61)


def test_explicit_cap4_integer_recovery_and_frontier_guards():
    pytest.importorskip('gurobipy')
    F=np.asarray([[1,0,0,0],[0,1,0,0],[0,0,1,0]],dtype=np.int8)
    zeroF=np.ones((1,4),dtype=np.int8);hint=[1,1,1,-3]
    point,_=bounded_integer_point(F,[1,1,1],zeroF,hint,'gurobi-nearest',3)
    assert point is None
    point,_=bounded_integer_point(F,[1,1,1],zeroF,hint,'gurobi-nearest',3,coefficient_cap=4,maximum_coefficients=466)
    assert point==(1,1,1,-3)
    with pytest.raises(ValueError):bounded_integer_point(F,[1,1,1],zeroF,hint,'z3-bv',3,coefficient_cap=4)
    with pytest.raises(ValueError):bounded_integer_point(F,[1,1,1],zeroF,hint,'gurobi-nearest',3,maximum_coefficients=10000)


def test_exact_face_fixings_and_tight_rows_are_applied_not_silently_ignored():
    pytest.importorskip('gurobipy')
    _,F=features(np.arange(4,dtype=np.uint64),2);bounds=[0,1,1,0];Z=F[[0,3]]
    point,_=bounded_integer_point(F,bounds,Z,[1,1,-2,0],'gurobi-feasible',3,
        fixed_coefficients=((2,-2),),tight_row_indices=(1,2))
    assert point==(1,1,-2,0)
    point,_=bounded_integer_point(F,bounds,Z,[0,0,0,0],'gurobi-feasible',3,fixed_coefficients=((0,0),))
    assert point is None
    with pytest.raises(ValueError):bounded_integer_point(F,bounds,Z,[0]*4,'gurobi-feasible',3,fixed_coefficients=((0,3),))
