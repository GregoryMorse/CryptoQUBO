from compiler.gate_plane_selection import select


def test_large_bank_positive_is_replayed_without_raising_the_MITM_guard():
    columns = [1 << i for i in range(66)]
    result = select(columns, sum(columns[:5]), 5, seconds=1)
    assert result['selected'] == list(range(5))
    assert not result['exact_cardinality_search']


def test_small_bank_keeps_exact_cardinality_decision():
    result = select([1, 2, 4], 7, 2, seconds=.2)
    assert result['selected'] is None and result['exact_cardinality_search']
