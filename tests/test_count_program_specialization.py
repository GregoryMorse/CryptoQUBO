from compiler.affine_count_circuit import CountBuilder, expression, verify
from compiler.count_program_specialization import specialize


def test_fixed_high_digit_and_duplicate_state_removed_exactly():
    b = CountBuilder(2)
    b.majority([expression(0, [(0, 1)]), expression(0, [(1, 1)]), expression(0, [(1, 1)])])
    source = dict(modulus=8, target=1, variables=3, auxiliary_bits=1,
        coefficients=b.coefficients(), affine_count_dag=b.proof_program(),
        left_offset=1, right_offset=1, left_weights=[2, 4, 0], right_weights=[2, 4, 0])
    verify(source)
    point = specialize(source, 4)
    assert point['variables'] == 1
    assert point['auxiliary_bits'] == 0
    assert point['affine_count_dag']['gates'] == []
    assert verify(point)['unit_pairs'] == 2
