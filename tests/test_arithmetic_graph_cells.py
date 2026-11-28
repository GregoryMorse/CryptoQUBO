from compiler.arithmetic_graph_cells import problem,readouts
from compiler.semantic_cell_replacement import prepare_projection
from compiler.local_function_scope import function_scope
from tests.test_six_cell_pair_graphs import nested_and
import numpy as np
import pytest


def test_joint_graph_control_is_exact_and_not_a_numerical_separator_claim():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True)as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError as exc:
        if exc.errno==10009:pytest.skip('Gurobi license unavailable to this local sandbox user;server control is required')
        raise
    from compiler.arithmetic_graph_cells import solve
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    bits=np.asarray([[(x>>i)&1 for i in range(4)]for x in range(16)],dtype=np.int64)
    target=2*(bits[:,0]*bits[:,1])+4*(bits[:,2]*bits[:,3])
    data=dict(effective_modulus=8,local_affine_table=np.column_stack((np.ones(16,dtype=np.int64),bits)),target_table=target)
    answer=solve(data,FiniteRelationCellCatalog(),seconds=15,threads=1,coefficient_cap=64)
    assert answer['status']=='independently_integer_verified_joint_arithmetic_graph'
    assert answer['exact_graph_verification']['full_cube_assignments_checked']==64


def test_face_cuts_are_true_quadratic_zero_implications_not_plane_free_requirements():
    from compiler.arithmetic_graph_cells import closure_implications
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    from compiler.six_cell_pair_graphs import graph_mask
    catalog=FiniteRelationCellCatalog();seed=nested_and()
    assert closure_implications(catalog,graph_mask(seed['code']))==[]
    # Independent three-input parity has no zero-aux quadratic graph.
    code=sum(((x&7).bit_count()%2)<<(2*x)for x in range(16))
    cuts=closure_implications(catalog,graph_mask(code));assert cuts
    for rule in cuts:
        wanted=sum(1<<w for w in rule['required_zero_points']);bad=rule['implied_zero_point']
        assert not np.any(((catalog.Z&np.uint64(wanted))==np.uint64(wanted))&((catalog.Z&np.uint64(1<<bad))==0))


def test_exact_bitvector_master_supports_nonlocal_coefficient_combinations():
    pytest.importorskip('z3')
    from compiler.arithmetic_graph_cells import solve_sat
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    bits=np.asarray([[(x>>i)&1 for i in range(4)]for x in range(16)],dtype=np.int64)
    target=2*(bits[:,0]*bits[:,1])+4*(bits[:,2]*bits[:,3])
    data=dict(effective_modulus=8,local_affine_table=np.column_stack((np.ones(16,dtype=np.int64),bits)),
        target_table=target,within_pattern_differences=np.asarray([[0,0,0,0,0]],dtype=np.int64))
    answer=solve_sat(data,FiniteRelationCellCatalog(),seconds=15)
    assert answer['status']=='independently_integer_verified_joint_arithmetic_graph'
    assert answer['exact_graph_verification']['full_cube_assignments_checked']==64


def test_redundant_readout_allows_forced_but_arithmetically_legal_zeros():
    from compiler.arithmetic_graph_cells import closure_implications
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    from compiler.six_cell_pair_graphs import graph_mask
    catalog=FiniteRelationCellCatalog()
    # Expose a*b on the first output. As a deliberately irrelevant choice,
    # select three-input parity for the second output. The selected graph
    # cannot itself be a six-bit QUBO, but unused output values are legal.
    u=[int((x&3)==3) for x in range(16)]
    code=sum((y+2*((x&7).bit_count()%2))<<(2*x) for x,y in enumerate(u))
    required=graph_mask(code)
    forbidden=sum(1<<(x+16*y) for x in range(16) for y in range(4) if (y&1)!=u[x])
    assert closure_implications(catalog,required)
    assert not closure_implications(catalog,required,forbidden=forbidden)
    q=catalog.synthesize_partial(required,forbidden,6)
    assert q['status']=='verified'
    assert q['zero_truth_mask'].bit_count()>16 and not q['zero_truth_mask']&forbidden


def test_exact_master_can_synthesize_a_colliding_readout():
    pytest.importorskip('z3')
    from compiler.arithmetic_graph_cells import solve_sat
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    bits=np.asarray([[(x>>i)&1 for i in range(4)]for x in range(16)],dtype=np.int64)
    data=dict(effective_modulus=8,local_affine_table=np.column_stack((np.ones(16,dtype=np.int64),bits)),
        target_table=bits[:,0]*bits[:,1]+bits[:,2]*bits[:,3])
    answer=solve_sat(data,FiniteRelationCellCatalog(),seconds=10,redundant_outputs=True)
    assert answer['status']=='independently_integer_verified_joint_arithmetic_graph'
    a,b=answer['output_weights']
    assert len({0,a,b,(a+b)%8})<4
    assert answer['exact_graph_verification']['full_cube_assignments_checked']==64
