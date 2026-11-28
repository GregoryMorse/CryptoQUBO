from compiler.mixed_majority_mux_recognition import recognize, compile_chart
from compiler.affine_count_circuit import verify
from tests.test_majority_cell_orientation import parent128
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def test_small_constructed_majority_chart_matches_full_native_oracle():
    source = parent128(); recognized = recognize(source)
    assert not recognized['unresolved_outputs']
    point = compile_chart(source, recognized)
    assert verify(point)['all_zero_words'] == verify_shared_leaf(point)['all_zero_words']


def test_integer_affine_wire_constants_do_not_silently_truncate_fractions():
    import pytest
    from compiler.affine_count_circuit import expression
    with pytest.raises(ValueError, match='integer affine constant'):
        expression(0.5)
