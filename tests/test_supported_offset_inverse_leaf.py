from itertools import combinations
import numpy as np
import pytest
from scripts.search_supported_offset_inverse_leaf import support_columns, expand_point, square_body_edges
from scripts.search_offset_routed_inverse_leaf import offset_geometry


def test_supported_graphs_contain_exact_seed_and_never_hide_counted_ports():
    case = offset_geometry(2048, extra_coordinates='first')
    supports = [support_columns(case, k) for k in ('source', 'routed', 'two-hop')]
    for columns in supports:
        assert set(range(case['width'])) <= set(columns)
        assert len(columns) < len(case['seed'])
        seed = np.asarray(case['seed'])
        assert tuple(expand_point(seed[list(columns)], columns, len(seed))) == tuple(seed)
    assert set(supports[0]) <= set(supports[1]) <= set(supports[2])


def test_two_hop_square_does_not_use_offset_stars_as_clique_shortcuts():
    n = 6
    pairs = list(combinations(range(n), 2))
    q = np.zeros(n*(n+1)//2+1, dtype=int)
    q[n+pairs.index((0, 1))] = 1
    q[n+pairs.index((1, 2))] = -1
    case = dict(width=n, seed=q, offset_one_ports=(4, 5))
    source = support_columns(case, 'source')
    assert n+pairs.index((0, 2)) not in source
    assert n+pairs.index((0, 3)) not in source
    two_hop=support_columns(case,'source-two-hop')
    assert n+pairs.index((0,2)) in two_hop and n+pairs.index((0,3)) not in two_hop
    edges = {(0, 1), (1, 2), *((i, j) for i, j in pairs if i in (4, 5) or j in (4, 5))}
    squared = square_body_edges(edges, n, {4, 5})
    assert (0, 2) in squared and (0, 3) not in squared and (2, 3) not in squared
    with pytest.raises(ValueError):
        support_columns(case, 'invalid')


def test_expansion_keeps_fractional_values_and_rejects_column_aliases():
    assert tuple(expand_point([.5, -1.5], (0, 3), 5)) == (.5, 0, 0, -1.5, 0)
    with pytest.raises(ValueError):
        expand_point([1, 2], (0, 0), 3)
    with pytest.raises(ValueError):
        expand_point([1], (4,), 3)
