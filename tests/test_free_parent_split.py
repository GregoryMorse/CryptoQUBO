import numpy as np
import pytest

from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import features, side_residues
from scripts.probe_free_parent_split import relation_groups, upper_energy_bounds
from scripts.probe_parent_weight_split import split_seed


@pytest.mark.parametrize('modulus,split', [(3, (0,)), (23, (0,)), (23, (0, 5))])
def test_groups_keep_every_redundant_valid_word_and_cover_all_unit_pairs(modulus, split):
    seed = split_seed(modulus, load_modular_cache()[modulus, 1, False], split)
    left, right = seed['left_basis'], seed['right_basis']
    required, groups = relation_groups(modulus, left, right)
    x, y = side_residues(left, modulus), side_residues(right, modulus)
    flattened = [word for group in groups.values() for word in group]
    assert len(flattened) == len(set(flattened))
    assert set(flattened) == set(map(int, np.flatnonzero(required == 0)))
    assert set(seed['selected_words']) <= set(flattened)
    assert len(flattened) > len(seed['selected_words'])
    for semantic, group in groups.items():
        assert semantic[0] * semantic[1] % modulus == 1
        for word in group:
            assert (int(x[word & ((1 << len(left)) - 1)]), int(y[word >> len(left)])) == semantic


def test_big_m_is_safe_for_every_integer_coefficient_box_vertex():
    _bits, matrix = features(np.arange(16), 4)
    bounds = upper_energy_bounds(matrix, 2)
    assert np.array_equal(matrix @ np.full(matrix.shape[1], 2), bounds)
    assert bounds[-1] == 22  # four linear, six pair, one constant features
    with pytest.raises(ValueError):
        upper_energy_bounds(matrix, 9)


def test_relation_group_guard_prevents_incomplete_interfaces_and_large_cube():
    with pytest.raises(ValueError):
        relation_groups(23, (1,), (1,))
    with pytest.raises(ValueError):
        relation_groups(23, (1,) * 7, (1,) * 6)
