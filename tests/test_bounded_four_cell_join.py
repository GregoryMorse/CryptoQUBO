import pytest
from compiler.bounded_four_cell_join import four_cell_join


def test_compressed_four_cell_join_recovers_exact_source_syndromes():
    values = [(1 << i) | (1 << (1000 + i)) for i in range(4)]
    result = four_cell_join(values, values[0] ^ values[1] ^ values[2] ^ values[3], seconds=1)
    assert result['status'] == 'four_cell_join_found'
    assert set(result['indices']) == set(range(4))
    assert result['compressed_syndrome_bits'] == 4
    assert result['estimated_maximum_pair_bytes'] < 2000


def test_four_cell_join_guard_precedes_pair_storage_and_no_negative_overclaim():
    with pytest.raises(ValueError, match='preallocation'):
        four_cell_join([1, 2, 4, 8], 15, seconds=1, maximum_bytes=1)
    result = four_cell_join([1, 2, 4], 7, seconds=1)
    assert result['indices'] is None and result['status'] == 'four_cell_join_exhausted'


def test_four_cell_fallback_refuses_an_unclosed_lower_order_scope():
    with pytest.raises(ValueError, match='lower-order two-cell'):
        four_cell_join([1, 2, 3, 4], 3, seconds=1)


def test_explicit_larger_budget_retains_absolute_safety_ceiling():
    assert four_cell_join([1, 2, 4, 8], 15, seconds=1, maximum_bytes=1536 * 2**20)['indices'] is not None
    with pytest.raises(ValueError, match='budget'):
        four_cell_join([1, 2, 4, 8], 15, seconds=1, maximum_bytes=1537 * 2**20)
