from compiler.affine_count_circuit import CountBuilder, expression, verify
from compiler.collective_count_replacement import repair, wire_bank
from compiler.boolean_readout_module import BooleanReadoutModule


def test_joint_two_old_counts_replaced_by_one_with_exact_inverse_graph():
    b = CountBuilder(6)
    incoming = [expression(1, [(0, -1)]), expression(0, [(2, 1)]), expression(0, [(3, 1)])]
    b.majority(incoming); b.majority(incoming)
    source = dict(modulus=128, target=1, variables=8, auxiliary_bits=1,
        coefficients=b.coefficients(), affine_count_dag=b.proof_program(),
        left_offset=5, left_weights=[42, 112, 72, 52, 96, 64, 64, 0],
        right_offset=77, right_weights=[2, 16, 120, 124, 32, 64, 0, 0])
    verify(source)
    report = repair(source, {6: 0, 7: 0})
    assert report['records']
    point = report['records'][0]['candidate']
    assert point['variables'] == 7 and point['auxiliary_bits'] == 0
    assert verify(point)['unit_pairs'] == 64


def test_count_parity_is_exposed_as_a_free_integer_affine_Boolean_wire():
    b = CountBuilder(3)
    b.majority([expression(0, [(i, 1)]) for i in range(3)])
    words = [raw | ((raw.bit_count() // 2) << 3) for raw in range(8)]
    module = BooleanReadoutModule(words, 4, 8)
    bank = wire_bank(module, b)
    parity = next(row for row in bank if 'count_parity_axes' in row['origin'])
    assert parity['expression'] == b.gates[0]['residual']
    assert parity['column'] == sum((raw.bit_count() & 1) << raw for raw in range(8))
