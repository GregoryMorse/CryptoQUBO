import pytest
from scripts.verify_polished_inverse_core import candidate_coefficients


def test_polish_candidate_flags_never_bypass_integer_shape_and_source_binding():
    case=dict(width=2)
    candidate=dict(status='verified_integer_counted_coefficient_improvement_REQUIRES_independent_replay',
        case=case,reference_sha256='source',best_core_coefficients=(1,1,-2,0))
    assert candidate_coefficients(candidate,case,'source')==(1,1,-2,0)
    with pytest.raises(ValueError,match='matching'):
        candidate_coefficients(candidate,case,'changed')
    candidate['best_core_coefficients']=(1.,1,-2,0)
    with pytest.raises(ValueError,match='integer'):
        candidate_coefficients(candidate,case,'source')
