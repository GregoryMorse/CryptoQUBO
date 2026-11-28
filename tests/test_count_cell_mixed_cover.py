from itertools import product
import numpy as np
from compiler.count_cell_mixed_cover import count_distances, best_cover
from compiler.current_care_technology import pack


def test_count_cost_BFS_has_exact_subset_witnesses():
    distance, words = count_distances([1, 2, 3], 2)
    assert list(map(int, distance)) == [0, 1, 1, 1]
    assert all(int(w).bit_count() == int(d) for w, d in zip(words, distance))


def test_mixed_cover_combines_one_MAJ_with_two_cached_counts():
    B = np.asarray(list(product(range(2), repeat=6)), dtype=np.int64)
    a, b, c, d, e, f = B.T
    counts = [[0, 1, 1, 0, 0, 0, 0], [0, 0, 0, 1, 1, 0, 0]]
    wires = [[0]+[int(i == j) for j in range(6)] for i in range(6)]
    target = pack(a*b ^ c*d ^ ((a*e) ^ (a*f) ^ (e*f)))
    result = best_cover(B, target, counts, wires, maximum_outputs=3, seconds=4)
    assert result['complete_iterator'] and result['best'] is not None
    assert result['best_output_cost'] <= 3
    assert result['best']['full_care_count_and_cell_identity_verified']


def test_in_span_carry_is_not_rejected_or_given_a_fictitious_independent_axis():
    B = np.asarray(list(product(range(2), repeat=4)), dtype=np.int64)
    a, b, c, d = B.T
    counts = [[0, 1, 1, 0, 0], [0, 0, 0, 1, 1]]
    wires = [[0]+[int(i == j) for j in range(4)] for i in range(4)]
    result = best_cover(B, pack(a*b ^ c*d), counts, wires, maximum_outputs=2, seconds=4)
    assert not result['target_outside_cached_count_span']
    assert result['complete_iterator'] and result['best_output_cost'] == 2
    assert result['best']['full_care_count_and_cell_identity_verified']
