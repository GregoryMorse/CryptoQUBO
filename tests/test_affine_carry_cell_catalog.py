from scripts.build_affine_carry_cell_catalog import affine_tables,build


def test_all_three_input_functions_have_a_verified_two_state_q2_affine_cell():
    payload=build();affine=affine_tables();covered=set()
    assert len(payload['entries'])==16
    for entry in payload['entries']:
        truth=entry['xor_output_truth_table'];mask=entry['affine_adjustment_mask']
        assert truth^affine[mask]==entry['canonical_affine_class']
        assert entry['maximum_absolute_coefficient']<=2
        assert entry['nonconstant_output_bits']<=2
        covered.update(entry['input_truth_tables_covered'])
    assert covered==set(range(256))
    assert payload['uniform_linear_inverse_compiler_proved'] is False
