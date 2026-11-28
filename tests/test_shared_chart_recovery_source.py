import pytest
from scripts.make_shared_chart_recovery_source import recovery_source


def penalty(q):
    return dict(status='sat',mode='product',modulus=2,target=1,left_basis=[1],right_basis=[1],
                auxiliary_bits=0,coefficients=q)


def test_gap_normalization_preserves_the_exact_shared_chart():
    result = recovery_source(penalty([-1,-1,0,2]),penalty([-2,-2,0,4]))
    assert result['selected_words'] == [3]
    assert result['attempts'][0]['continuous_coefficients'] == [-1,-1,0,2]
    assert result['attempts'][0]['exactly_normalized_invalid_gap'] == 2
    assert not result['attempts'][0]['LP_optimality_claimed']


def test_different_interfaces_cannot_be_silently_mixed():
    with pytest.raises(ValueError):
        recovery_source(penalty([-1,-1,0,2]),dict(penalty([-1,-1,0,2]),target=0))
