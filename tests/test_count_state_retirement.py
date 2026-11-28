import pytest
from compiler.affine_count_circuit import CountBuilder, expression, verify
from compiler.count_state_retirement import trial, rebuild


def test_delete_unneeded_count_root_and_refit_exact_integer_readout():
    b = CountBuilder(2)
    b.majority([expression(0, [(0, 1)]), expression(0, [(1, 1)]), expression(0, [(1, 1)])])
    source = dict(modulus=8, target=1, variables=3, auxiliary_bits=1,
        coefficients=b.coefficients(), affine_count_dag=b.proof_program(),
        left_offset=1, right_offset=1, left_weights=[2, 4, 0], right_weights=[2, 4, 0])
    verify(source)
    for bit in (0, 1):
        result = trial(source, {2: bit})
        assert result['status'] == 'exact_retired_count_program_verified'
        assert result['candidate']['variables'] == 2
        assert verify(result['candidate'])['unit_pairs'] == 4
    with pytest.raises(ValueError):
        rebuild(source, {0: 0})
