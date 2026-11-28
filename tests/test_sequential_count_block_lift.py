import copy
import pytest
from compiler.certified_cell_program import FORMAT
from compiler.sequential_count_block_lift import construct, verify, counter_gate_blocks
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate


def source():
    parent = dict(modulus=4, target=1, variables=1, auxiliary_bits=0,
        coefficients=[0, 0], left_offset=1, right_offset=1, left_weights=[2], right_weights=[2],
        certified_cell_program=dict(format=FORMAT, variables=1, atoms=[]))
    parent['verification'] = verify_shared_leaf_certificate(parent)
    return parent


def test_sequential_counter_then_AND_matches_every_native_assignment():
    parent = source()
    blocks = [dict(form=[0, 2], weights=[2, 4]), dict(form=[0, 0, 1, 1], weights=[2])]
    child = construct(parent, blocks, [0, 1]); proof = verify(parent, child)
    native = verify_shared_leaf_certificate(child)
    assert proof['all_zero_words'] == native['all_zero_words']
    assert proof['unit_pairs'] == 4 and child['variables'] == 5
    assert all(energy(child['coefficients'], child['variables'], w) >= 0 for w in range(32))
    for key in ('coefficients', 'left_weights'):
        bad = copy.deepcopy(child); bad[key][0] += 1
        with pytest.raises(ValueError):
            verify(parent, bad)


def test_future_output_references_and_invalid_zero_graph_ranges_are_rejected():
    parent = source()
    with pytest.raises(ValueError, match='earlier'):
        construct(parent, [dict(form=[0, 2, 1], weights=[2, 4])], [0, 1])
    child = construct(parent, [dict(form=[10, 0], weights=[2, 4])], [0, 1])
    with pytest.raises(ValueError, match='range'):
        verify(parent, child)


def test_counter_gate_builder_matches_native_arithmetic_for_all_polarities():
    from compiler.cascaded_counter_cells import gate_specs, gate_output
    parent = source()
    for kind, phase in gate_specs():
        # First counter on2*b givesu=b,v=0;the known third wire isb.
        g0 = gate_output(0, 0, 0, kind, phase, 1)
        g1 = 1 ^ gate_output(1, 0, 1, kind, phase, 1)
        blocks = counter_gate_blocks(1, [0, 2], kind, phase, [0, 1], [])
        child = construct(parent, blocks, [g0, g0 ^ g1])
        proof = verify(parent, child); native = verify_shared_leaf_certificate(child)
        assert proof['all_zero_words'] == native['all_zero_words']
