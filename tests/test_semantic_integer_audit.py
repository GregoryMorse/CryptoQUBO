import numpy as np
import pytest
from scripts.audit_semantic_integer_search import literal_labels, literal_witness


def test_independent_arithmetic_labels_and_literal_witness():
    decoder = dict(modulus=16, target=1, left_offset=1, right_offset=1,
                   left_weights=[8, 8, 8], right_weights=[0, 0, 0])
    assert literal_labels(range(8), decoder, 3).tolist() == [0, 1, 1, 0, 1, 0, 0, 1]
    q = np.array([1, 1, 1, -3, 0, 0, 0])
    expected = dict(word=3, energy=-1, threshold=0)
    assert literal_witness(q, 3, 3, decoder, expected) == expected
    with pytest.raises(ValueError):
        literal_witness(q, 3, 3, decoder, dict(expected, energy=0))


def test_independent_free_high_branch_is_not_ignored():
    decoder = dict(modulus=16, target=1, left_offset=1, right_offset=1,
                   left_weights=[0, 0], right_weights=[0, 1])
    assert literal_labels([0, 1], decoder, 1).tolist() == [1, 1]
