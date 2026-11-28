import numpy as np
import pytest

from compiler.projective_qubo import lift_matrix, project_word
from scripts.optimize_projective_leaf import half_rows, solve_master
from scripts.polish_streaming_fixed_leaf import features
from scripts.polish_upper_prime_zerofield import centered_rows
from scripts.sweep_native_leaf_gauges import gauge_between, gauge_sweep
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, shared_leaf_rank


@pytest.mark.parametrize("root", (0,2,5))
def test_integral_projective_lift_preserves_every_boolean_energy(root):
    width = 6
    lift, subset = lift_matrix(width,root)
    y = np.arange(lift.shape[1],dtype=np.int64)-7
    native = lift@y
    assert np.array_equal(native[subset],y)
    assert not np.any(centered_rows(width)@native)
    full = features(range(1<<width),width)[1]
    projected = features([project_word(w,width,root) for w in range(1<<width)],width-1)[1][:,:-1]
    assert np.array_equal(full@native,projected@y)


@pytest.mark.parametrize("local", (False,True))
@pytest.mark.parametrize("pair_only", (False,True))
def test_warm_integer_master_finds_smaller_exact_coefficient(local, pair_only):
    pytest.importorskip("pyscipopt")
    chart = dict(modulus=3,target=1,variables=2,auxiliary_bits=0,
                 left_offset=1,right_offset=1,left_weights=[1,0],right_weights=[0,1])
    L,_ = lift_matrix(2,1)
    F,rhs = half_rows(chart,1,[1,2])
    Z,_ = half_rows(chart,1,[0,3])
    seed = np.array([2],dtype=np.int64)
    _, points, _ = solve_master(F,rhs,Z,L,seed,4,3,0,
                                kernel=np.eye(1,dtype=np.int64) if local else None,radius=2 if local else None,
                                pair_only_width=2 if pair_only else None)
    assert points[0].tolist()==[1]
    assert (L@points[0]).tolist()==[1,1,-2,0]


def test_exhaustive_gauge_sweep_matches_direct_affine_rebuild():
    source = dict(modulus=3,target=1,variables=2,auxiliary_bits=0,
                  left_offset=1,right_offset=1,left_weights=[1,0],right_weights=[0,1],
                  coefficients=[1,1,-2,0])
    chart = complement_shared_leaf(source,1)
    assert chart["coefficients"][-1] == 1
    assert gauge_between(source,chart) == 1
    audit, child = gauge_sweep(chart,chunk=2)
    rank, expected = min((shared_leaf_rank(complement_shared_leaf(chart,w)),w) for w in range(4))
    assert audit["gauges"] == 4 and audit["winning_gauge"] == expected
    assert shared_leaf_rank(child) == rank
    assert child["verification"]["unit_pairs"] == 2
