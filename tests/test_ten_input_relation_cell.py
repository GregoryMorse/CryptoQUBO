import pytest
from compiler.promised_counter_cell import synthesize


def test_explicit_one_input_window_extension_still_verifies_the_entire4096_cube():
    with pytest.raises(ValueError):synthesize(10,{0:0},seconds=1)
    result=synthesize(10,{0:0},seconds=1,maximum_inputs=10)
    assert result['candidate']is not None
    assert result['candidate']['all_local_assignments_checked']==4096
    assert result['candidate']['global_local_nonnegativity_proved']
