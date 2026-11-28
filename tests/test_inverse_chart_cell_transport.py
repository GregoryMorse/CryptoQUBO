from itertools import product
import numpy as np
import pytest
from compiler.inverse_chart_cell_transport import transfer


def test_affine_coordinate_complements_transport_functions_not_indices():
    source = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    target = np.column_stack((1-source[:, 2], source[:, 0], 1-source[:, 1]))
    result = transfer(source, target, list(range(8)), [[0, 1, 0, 0], [0, 1, 1, 1]], maximum_value=3)
    assert len(result['accepted']) == 2
    A = np.column_stack((np.ones(8, dtype=np.int64), target))
    assert np.array_equal(A @ np.asarray(result['accepted'][0]['form']), source[:, 0])
    assert np.array_equal(A @ np.asarray(result['accepted'][1]['form']), source.sum(axis=1))


def test_a_nonlinear_bijection_does_not_make_every_transported_wire_free():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    lookup = {tuple(row): i for i, row in enumerate(B)}
    permutation = [lookup[(int(a ^ b), int(b), int(c))] for a, b, c in B]
    result = transfer(B, B, permutation, [[0, 1, 0, 0], [0, 0, 1, 0]], maximum_value=1)
    assert [v['source_index'] for v in result['accepted']] == [1]
    assert sum(result['rejected'].values()) == 1


def test_nonbijective_row_selection_is_not_a_valid_chart_transfer():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    with pytest.raises(ValueError, match='row bijection'):
        transfer(B, B, [0]*8, [[0, 1, 0, 0]], maximum_value=1)
