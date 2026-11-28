from tests.test_majority_cell_orientation import parent128
from compiler.affine_count_circuit import CountBuilder, expression, verify
from compiler.majority_count_program import circuit_from_leaf, attach_proof
from compiler.majority_cell_orientation import reconstruct
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def test_phase_bridge_matches_two_differently_implemented_whole_cube_oracles():
    point = parent128(); builder = CountBuilder(6)
    builder.majority([expression(0, [(i, 1)]) for i in range(3)])
    point['affine_count_dag'] = builder.proof_program()
    circuit = circuit_from_leaf(point)
    changed = reconstruct(point, circuit, {6: 1})
    attach_proof(changed, circuit, {6: 1})
    assert verify(changed)['all_zero_words'] == verify_shared_leaf(changed)['all_zero_words']
