import copy
import itertools
import pytest
from compiler.affine_count_circuit import expression, add, scale, value, root_coefficients, CountBuilder, verify
from scripts.audit_partial_alias_candidate import scalar_energy


def test_integer_affine_root_is_exact_and_nonnegative_outside_boolean_wire_domain():
    part = expression(-3, [(0, 4), (1, -2), (2, 1)])
    q = root_coefficients(part, 3)
    for word in range(8):
        t = value(part, word)
        assert scalar_energy(q, 3, word) == t * (t - 1) // 2 >= 0


def test_arbitrary_weight_equal_mux_integer_identity_and_virtual_descendant():
    builder = CountBuilder(4); inputs = [expression(0, [(i, 1)]) for i in range(4)]
    mux = builder.equal_mux(inputs); result = builder.majority([mux, inputs[0], inputs[2]])
    q = builder.coefficients()
    for word in range(1 << builder.width):
        assert scalar_energy(q, builder.width, word) >= 0
    for raw in range(16):
        word = raw
        for gate in builder.gates:
            carry = sum(value(x, word) for x in gate['inputs']) // 2
            for j, axis in enumerate(gate['carry_axes']):
                word |= (carry >> j & 1) << axis
        a, d, b, c = [raw >> i & 1 for i in range(4)]
        assert value(mux, word) == (b if a == d else c)
        assert value(result, word) == int(value(mux, word) + a + b >= 2)
        assert scalar_energy(q, builder.width, word) == 0


def test_count_DAG_certificate_rejects_tampering_and_cycles_against_full_native_cube():
    from tests.test_majority_cell_orientation import parent128
    parent = parent128(); builder = CountBuilder(6)
    builder.majority([expression(0, [(i, 1)]) for i in range(3)])
    leaf = dict(parent, affine_count_dag=builder.proof_program(), coefficients=builder.coefficients())
    proof = verify(leaf)
    assert proof['all_zero_words'] == parent['verification']['all_zero_words']
    assert proof['unit_pairs'] == 64 and proof['native_assignments_proved_nonnegative'] == 128
    assert proof['invalid_semantic_gap'] == 1 and proof['exact_gap_witness']['energy'] == 1
    bad = copy.deepcopy(leaf); bad['coefficients'][0] += 1
    with pytest.raises(ValueError, match='whole polynomial'):
        verify(bad)
    bad = copy.deepcopy(leaf); bad['affine_count_dag']['gates'][0]['inputs'][0] = expression(0, [(6, 1)])
    with pytest.raises(ValueError, match='cyclic'):
        verify(bad)


def test_dead_count_elimination_reconstructs_a_fresh_exact_projected_program():
    from tests.test_majority_cell_orientation import parent128
    from compiler.affine_count_circuit import prune_unused
    source = parent128(); builder = CountBuilder(6)
    builder.majority([expression(0, [(i, 1)]) for i in range(3)])
    builder.majority([expression(0, [(i, 1)]) for i in range(3, 6)])
    leaf = dict(source, variables=8, auxiliary_bits=1, coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program(), left_weights=[*source['left_weights'], 0],
        right_weights=[*source['right_weights'], 0])
    assert verify(leaf)['unit_pairs'] == 64
    reduced = prune_unused(leaf)
    assert reduced['variables'] == 7 and reduced['auxiliary_bits'] == 0
    assert reduced['pruned_unused_physical_states'] == [7]
    assert verify(reduced)['all_zero_words'] == source['verification']['all_zero_words']
