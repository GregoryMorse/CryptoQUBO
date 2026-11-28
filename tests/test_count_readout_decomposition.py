import pytest
from compiler.count_readout_decomposition import three_readout_decompositions


def test_exact_three_readout_recognition_includes_repetitions_and_complements():
    pool = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    counts = [[0, 1, 1, 1], [0, 2, 1, 0], [2, -1, 1, -1]]
    r = three_readout_decompositions(counts, pool)
    assert all(x['readouts'] is not None for x in r['records'])
    assert all(list(map(sum, zip(*x['readouts']))) == f for f, x in zip(counts, r['records']))


def test_failure_is_limited_to_supplied_bank_and_bad_shapes_are_rejected():
    r = three_readout_decompositions([[0, 1, 1]], [[0, 1, 0]])
    assert r['records'][0]['status'].endswith('NOT_general_exclusion')
    with pytest.raises(ValueError, match='bounded'):
        three_readout_decompositions([[0, 1]], [[0, 1, 0]])
