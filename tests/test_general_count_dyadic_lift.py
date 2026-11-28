import copy
import pytest
from compiler.certified_cell_program import FORMAT
from compiler.general_count_dyadic_lift import construct, attach
from compiler.certified_cell_gauge import gauged_lift
from compiler.majority_polarity_ports import orbit_wires
from compiler.affine_port_lift_certificate import verify as verify_typed
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, verify_shared_leaf_certificate


def parent():
    return dict(modulus=4, target=1, variables=1, auxiliary_bits=0,
        coefficients=[0, 0], left_offset=1, right_offset=1,
        left_weights=[2], right_weights=[2],
        certified_cell_program=dict(format=FORMAT, variables=1, atoms=[]))


def fixture():
    p = parent()
    return attach(p, construct(p, [[0, 2]], [0, 1]))


def test_general_count_portable_proof_agrees_with_full_native_cube():
    point = fixture()
    typed = verify_typed(point)
    native = verify_shared_leaf(point)
    assert typed['all_zero_words'] == native['all_zero_words']
    assert typed['unit_pairs'] == 4 and typed['complete_parent_count_ranges_replayed']
    assert typed['invalid_semantic_gap'] == 1
    assert not typed['independent_full_child_native_cube_enumerated']


def test_general_count_gauge_transport_and_free_wires_replay():
    point = gauged_lift(fixture(), 1)
    proof = verify_typed(point)
    assert len(proof['all_zero_words']) == 4
    base, extra, report = orbit_wires(point, proof['all_zero_words'])
    assert base and report['new_physical_variables'] == 0


def test_out_of_range_count_is_rejected_not_assumed_a_Boolean_gate():
    p = parent()
    point = attach(p, construct(p, [[0, 4]], [0, 1]))
    with pytest.raises(ValueError, match='outside0..3'):
        verify_typed(point)


@pytest.mark.parametrize('kind', ['energy', 'readout', 'count', 'phase', 'parent'])
def test_general_count_certificate_tampering_is_rejected(kind):
    point = fixture()
    bad = copy.deepcopy(point)
    if kind == 'energy':
        bad['coefficients'][0] += 1
    elif kind == 'readout':
        bad['left_offset'] ^= 1
    elif kind == 'count':
        bad['affine_port_lift']['forms'][0][1] = 3
    elif kind == 'phase':
        bad['affine_port_lift']['phase'][0] = 1
    else:
        bad['affine_port_lift']['parent']['left_weights'][0] = 1
    with pytest.raises(ValueError):
        verify_typed(bad)


def test_large_API_uses_the_portable_general_count_proof_not_a_raised_cube_guard():
    from compiler.affine_count_circuit import CountBuilder, expression
    builder = CountBuilder(1)
    port = expression(0, [(0, 1)])
    for _ in range(24):
        port = builder.majority([port, port, port])
    p = dict(modulus=4, target=1, variables=25, auxiliary_bits=0,
        coefficients=builder.coefficients(), affine_count_dag=builder.proof_program(),
        left_offset=1, right_offset=1, left_weights=[2]*25, right_weights=[2]*25)
    point = attach(p, construct(p, [[0, 2, *([0]*24)]], [0, 1, *([0]*24)]))
    proof = verify_shared_leaf_certificate(point)
    assert point['variables'] == 27 and proof['unit_pairs'] == 4
    assert proof['complete_parent_count_ranges_replayed']


def test_general_count_syntax_keeps_existing_width_and_exactness_guards():
    with pytest.raises(ValueError):
        construct(parent(), [[0, 2.0]], [0, 1])
    with pytest.raises(ValueError):
        construct(parent(), [[0, 2]], [0, 1.0])
    with pytest.raises(ValueError):
        construct(parent(), [[0, 2]]*9, [0, 1])
