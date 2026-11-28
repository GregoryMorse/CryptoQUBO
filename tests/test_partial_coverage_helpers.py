import numpy as np
import pytest
from scripts.refine_dyadic_partial_zero_faces import fixed_phase_zero_support,feasible_coverage_start


def test_exact_coverage_cut_specialization_and_forgery():
    matrix=np.asarray([[0,1],[1,1],[0,1]],dtype=np.int64)
    proof=dict(gap_rows=[0],gap_weights=[1],zero_rows=[2],zero_weights=[-1])
    assert fixed_phase_zero_support(matrix,np.asarray([1,0,0]),matrix,proof)==(2,)
    assert fixed_phase_zero_support(matrix,np.asarray([0,0,0]),matrix,proof) is None
    assert fixed_phase_zero_support(matrix,np.asarray([1,0,1]),matrix,proof) is None
    with pytest.raises(ValueError,match='exactly zero'):
        fixed_phase_zero_support(matrix,np.asarray([1,0,0]),matrix,dict(proof,zero_weights=[-2]))


def test_numeric_start_constant_bump_uses_last_coordinate(monkeypatch):
    import scripts.refine_dyadic_partial_zero_faces as module
    case=dict(g=dict(matrix=np.asarray([[0,1],[1,1]],dtype=np.int64)),
        case=dict(reduced=dict(invalid_matrix=np.asarray([[1,1]],dtype=np.int64))),
        groups={1:np.asarray([0]),3:np.asarray([1])})
    monkeypatch.setattr(module,'required',lambda case,phase:np.zeros(2,dtype=np.int8))
    q,rhs,groups,selected,covered,bump=feasible_coverage_start(case,[-2.,0.],())
    assert bump==3 and q.tolist()==[-2.,3.]
    assert not covered.any()
    assert (case['g']['matrix'] @ q>=rhs).all()
    assert (case['case']['reduced']['invalid_matrix'] @ q>=1).all()
