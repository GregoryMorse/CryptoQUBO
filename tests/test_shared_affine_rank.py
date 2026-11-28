import numpy as np
import pytest
from scripts.probe_shared_affine_rank import affine_chart_rank


def test_complete_cube_has_no_affine_relation():
    bits = np.asarray([[w >> i & 1 for i in range(4)] for w in range(16)])
    result = affine_chart_rank(bits)
    assert result['full_rational_rank_certified']
    assert result['modular_rank'] == 5
    assert result['exact_affine_relations'] == []


def test_complementary_majorities_expose_exact_relation():
    rows = []
    for word in range(8):
        a, b, c = (word >> i & 1 for i in range(3))
        rows.append((a, b, c, int(a+b+c >= 2), int(a+b+1-c >= 2)))
    result = affine_chart_rank(rows)
    assert not result['full_rational_rank_certified']
    assert result['rational_rank'] == 5
    assert result['exact_affine_relations'] == [[0, 1, 1, 0, -1, -1]]


def test_rank_requires_a_boolean_nonempty_chart():
    with pytest.raises(ValueError):
        affine_chart_rank([[0, 2]])
    with pytest.raises(ValueError):
        affine_chart_rank(np.empty((0, 3)))
