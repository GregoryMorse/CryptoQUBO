from copy import deepcopy
import pytest
from compiler.three_input_parity_cells import compile_truth, truth_from_anf, verify, templates


def test_all_256_boolean_functions_have_exact_bounded_local_parity_cells():
    for truth in range(256):
        cell = compile_truth(truth)
        checked = verify(cell)
        assert cell['physical_state_cost'] <= 2 and cell['maxQ'] <= 2
        assert max(map(abs, cell['coefficients']), default=0) <= 2
        assert checked['unique_physical_output_graph'] and checked['exact_parity_readout']


def test_sixteen_affine_cosets_have_explicit_state_costs():
    assert len(templates()) == 16
    for row in templates():
        q, c = row['quadratic_anf_mask'], row['cubic_anf_bit']
        expected = 2 if c or q.bit_count() == 2 else 1 if q else 0
        assert row['physical_state_cost'] == expected
        assert row['truth_byte'] == truth_from_anf(q, c)


def test_parity_is_free_readout_not_a_falsely_materialized_output_wire():
    truth = truth_from_anf(0, 0, linear=7)
    cell = compile_truth(truth)
    assert cell['physical_state_cost'] == 0 and not cell['gates']
    assert cell['decoder_input_mask'] == 7
    assert 'NOT_an_unconditionally_free_materialized' in cell['output_interface']


def test_modifying_coefficients_or_readout_cannot_pass_verification():
    cell = compile_truth(truth_from_anf(5, 1))
    bad = deepcopy(cell)
    bad['coefficients'][0] += 1
    with pytest.raises(ValueError, match='differs'):
        verify(bad)
    bad = deepcopy(cell)
    bad['decoder_constant'] ^= 1
    with pytest.raises(ValueError, match='differs'):
        verify(bad)
