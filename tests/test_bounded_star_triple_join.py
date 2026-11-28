import time

from scripts.search_promoted_star_carry import six_star_join


def test_bucketed_join_finds_six_distinct_terms_without_growing_the_table():
    items=[(1<<i,i)for i in range(10)]
    target=sum(1<<i for i in(0,2,4,6,8,9))
    cells,proof=six_star_join(items,target,deadline=time.monotonic()+5,maximum_table_entries=48)
    assert proof['status']=='six_star_gates'and len(set(cells))==6
    assert sum(1<<i for i in cells)==target
    assert proof['buckets']>1 and proof['triple_table_peak']<=48


def test_bucketed_negative_finishes_all_buckets_before_claiming_no_match():
    items=[(1<<i,i)for i in range(8)]
    cells,proof=six_star_join(items,1<<15,deadline=time.monotonic()+5,maximum_table_entries=40)
    assert cells is None and proof['status']=='complete_six_star_join_no_match'
    assert proof['completed_buckets']==proof['buckets']


def test_deadline_is_not_reported_as_infeasibility():
    cells,proof=six_star_join([(1<<i,i)for i in range(8)],63,deadline=0)
    assert cells is None and proof['status']=='deadline_six_star_search'


def test_skewed_hash_occupancy_stops_at_the_hard_cap_not_a_false_negative():
    # Int hashes of these values all have the same low bits.
    items=[(1<<(20+i),i)for i in range(8)]
    cells,proof=six_star_join(items,1<<50,deadline=time.monotonic()+5,maximum_table_entries=8)
    assert cells is None and proof['status']=='resource_capped_six_star_search'
    assert proof['triple_table_peak']==8
