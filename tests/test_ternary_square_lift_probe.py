import pytest

from scripts.generate_ternary_square_lift_probe import ternary_lift_pairs


def test_ternary_lift_interfaces_are_covered_and_widths_stay_compact():
    report = ternary_lift_pairs()
    assert report['modulus'] == 81
    assert report['information_width_of_square_output'] == 5
    assert len(report['records']) == 6
    assert {row['radix_variables'] for row in report['records']} == {14,15}
    assert sum(row['true_input_parent'] and row['true_output_parent']
               for row in report['records']) == 2


def test_dense_descent_limit_is_explicit_and_fails_before_matrix_allocation(monkeypatch):
    pytest.importorskip('gurobipy')
    import scripts.search_square_energy_descent as descent
    def unexpected_allocation(*args):
        raise AssertionError('oversized dense matrix was allocated')
    monkeypatch.setattr(descent,'square_table',unexpected_allocation)
    with pytest.raises(ValueError,match='explicitly selected'):
        descent.search(81,(1,)*8,(1,)*7,source={})
    with pytest.raises(ValueError,match='explicitly selected'):
        descent.search(81,(1,)*9,(1,)*7,source={},maximum_original_variables=15)
