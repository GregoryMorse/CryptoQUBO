from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from scripts.search_weighted_affine_mux_residual import rows, scalar_extension, parity_signature, low_bit_column


def test_exact_scalar_extension_and_parity_signature_are_not_numeric_relaxations():
    packed = (15, 10, 12); matrix = rows(packed, 4)
    quotient = compile_full_rank_power_two_quotient(matrix, 8)
    new = 8; target = (1, 2, 1, 5)
    assert scalar_extension(quotient, quotient.syndrome(target), new, 4) == 3
    assert scalar_extension(quotient, quotient.syndrome(target), 0, 4) is None
    signature = parity_signature(quotient, packed, new)
    expected = sum((v & 1) << row for row, v in zip(quotient.free_rows, quotient.syndrome((0, 0, 0, 1))))
    assert signature == expected


def test_weighted_residue_filter_extracts_parity_not_nonzero_truth():
    assert low_bit_column([0, 4, 5, 1]) == 12
    assert low_bit_column([1, 2, 1, 5]) == 13


def test_direct_AND_cell_uses_a_nonnegative_integer_count_root():
    from compiler.affine_count_circuit import CountBuilder, expression, value
    from scripts.search_weighted_affine_mux_residual import emit
    from scripts.audit_partial_alias_candidate import scalar_energy
    builder = CountBuilder(2); wires = {i: expression(0, [(i, 1)]) for i in range(2)}
    result = emit(builder, wires, dict(kind='and', inputs=[0, 1], phase=0))
    for word in range(8):
        energy = scalar_energy(builder.coefficients(), 3, word)
        assert energy >= 0
        assert (energy == 0) == (value(result, word) == ((word & 1) & (word >> 1 & 1)))
