import numpy as np
import pytest

from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_streaming_lattice_recovery import (
    validate_kernel_candidate,source_blended_target,rational_kernel_with_incumbent,integer_lattice_repair,
    validate_reference_only_mode)


@pytest.mark.parametrize('method,blends,radius,compare',[
    ('rational-with-incumbent',[0],0,False),('lll-embedding',[.125],0,False),
    ('lll-embedding',[0],1,False),('lll-embedding',[0],0,True)])
def test_off_chart_reference_cannot_enter_the_new_chart_generated_lattice(method,blends,radius,compare):
    with pytest.raises(ValueError):validate_reference_only_mode(method,blends,radius,compare)
    validate_reference_only_mode('lll-embedding',[0],0)


def test_integer_lattice_gate_rejects_corrupted_zero_equations_and_float_coefficients():
    _,matrix = features([0,3],2)
    assert validate_kernel_candidate(matrix,(1,1,-2,0))
    assert not validate_kernel_candidate(matrix,(1,1,-1,0))
    assert not validate_kernel_candidate(matrix,(1,1,-2,0.1))
    assert not validate_kernel_candidate(matrix,(1,1,-2,10**10))


def test_blended_target_uses_incumbent_gap_not_coefficient_normalization():
    np.testing.assert_array_equal(source_blended_target([1,2],[4,8],2,2,0.5),[3,6])
    with pytest.raises(ValueError,match='gap'):
        source_blended_target([1],[4],0,1,0.5)


def test_rational_sublattice_includes_incumbent_and_preserves_exact_zero_equations():
    import sympy as sp
    equalities = np.asarray([[2,1,1]])
    incumbent = (-1,1,1)
    basis = rational_kernel_with_incumbent(equalities,incumbent)
    assert basis.rows == 2 and basis.cols == 3
    assert sp.Matrix(equalities)*basis.T == sp.zeros(1,2)
    coordinates,_parameters = basis.T.gauss_jordan_solve(sp.Matrix(incumbent))
    assert all(value.q == 1 for value in coordinates)


@pytest.mark.parametrize('candidate,cap',[((0,0,0,0),2),((-1,-1,0,2),1)])
def test_licensed_lattice_coordinate_repair_separates_unloaded_invalid_assignments(candidate,cap):
    gp = pytest.importorskip('gurobipy')
    try:
        control_model = gp.Model('licensed_test_preflight')
    except gp.GurobiError as error:
        if error.errno == 10009:
            pytest.skip(f'Gurobi license is unavailable for this execution user: {error}')
        raise
    control_model.dispose()
    from scripts.polish_streaming_fixed_leaf import side_residues,separate
    source = dict(status='sat',mode='product',modulus=2,target=1,left_basis=[1],right_basis=[1])
    _,matrix = features([3],2)
    basis = rational_kernel_with_incumbent(matrix,[-1,-1,0,2])
    active = {3}
    checkpoints=[]
    repaired,_status = integer_lattice_repair(source,side_residues([1],2),side_residues([1],2),
        np.asarray(basis.tolist(),dtype=np.int64),candidate,active,cap=cap,radius=2,timeout=2,threads=1,
        checkpoint=lambda q,a=None:checkpoints.append((tuple(q),None if a is None else a['status'])))
    assert repaired is not None
    bad,audit = separate(repaired,side_residues([1],2),side_residues([1],2),2,1,exact=True)
    assert not bad and audit['status'] == 'verified'
    assert len(active) > 1
    assert checkpoints and checkpoints[0][1] is None and checkpoints[-1][1]=='verified'
    assert max(map(abs,repaired))<=cap
