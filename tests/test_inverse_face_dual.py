import pytest

from compiler.projective_qubo import lift_matrix
from scripts.close_residual_inverse_fibers import replay_face_bound


def test_face_dual_replay_forces_a_positive_energy_exactly():
    chart=dict(variables=2,modulus=3,left_weights=[1,0],right_weights=[0,1],left_offset=1,right_offset=1)
    L,_=lift_matrix(2,1)
    proof=dict(denominator=100,rows=[[1,100]],equalities=[],edges=[])
    assert replay_face_bound(chart,L,[0],[1],8,proof)==1
    assert replay_face_bound(chart,L,[0],[1],8,dict(proof,rows=[[1,99]]))==pytest.approx(.83)
    with pytest.raises(ValueError):
        replay_face_bound(chart,L,[0],[1],8,dict(proof,rows=[[1,-100]]))
