from scripts.search_high_sector_state_compression import sector_partitions, grouped_case
from scripts.compile_sector_trace_mobius_leaf import compile_leaf, verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality


def test_all_thirteen_collective_state_partitions_preserve_every_unit_witness():
    rows = sector_partitions()
    assert len(rows) == len(set(rows)) == 13
    assert sum(len(p) == 2 for p in rows) == 7
    assert sum(len(p) == 3 for p in rows) == 6
    for partition in rows:
        case = grouped_case(partition)
        assert 'known_cell_q' not in case
        assert case['removed_product_masks'] == (12, 18, 33, 7)
        assert copied_quality(compile_leaf(case['problem']))[0] == 28+len(partition)
        assert verify_sector_witnesses(case['problem'], compile_leaf(case['problem']))['unit_pairs'] == 1024
