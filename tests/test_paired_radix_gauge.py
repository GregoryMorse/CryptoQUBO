import numpy as np
import pytest

from scripts.polish_paired_radix_gauge import transform_pair_gauge
from scripts.polish_streaming_fixed_leaf import features


def test_pair_gauge_polynomial_identity_on_entire_small_cube():
    rng = np.random.default_rng(712)
    q = rng.integers(-20,21,22)
    words = np.arange(64,dtype=np.uint64)
    bits,matrix = features(words,6)
    for mask in range(8):
        transformed,permutation,complemented = transform_pair_gauge(q,6,[(0,1),(2,3),(4,5)],mask)
        old_bits = np.where(complemented,1-bits[:,permutation],bits[:,permutation])
        old_words = old_bits @ (1 << np.arange(6))
        assert np.array_equal(matrix @ transformed,features(old_words,6)[1] @ q)
        # Paired decoder values are unchanged, not merely negated.
        assert np.array_equal(bits @ np.array([-1,1,-3,3,-9,9]),
                              old_bits @ np.array([-1,1,-3,3,-9,9]))


def test_pair_gauge_is_involutive_and_rejects_overlapping_ports():
    q = tuple(range(11))
    first = transform_pair_gauge(q,4,[(0,1),(2,3)],3)[0]
    assert transform_pair_gauge(first,4,[(0,1),(2,3)],3)[0] == q
    with pytest.raises(ValueError,match='disjoint'):
        transform_pair_gauge(q,4,[(0,1),(1,2)],1)
