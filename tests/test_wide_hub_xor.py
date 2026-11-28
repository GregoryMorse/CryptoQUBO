from itertools import combinations
import shutil

import pytest

from scripts.probe_wide_hub_xor import count_options,shape_join


def test_seven_input_range_census_is_full_care_exact():
    words=[w for w in range(128) if 2<=w.bit_count()<=5]
    cols=[(1<<len(words))-1,*[sum(((w>>i)&1)<<j for j,w in enumerate(words)) for i in range(7)]]
    want=set()
    for mask in range(128):
        for off in range(5):
            if all(0<=(w^mask).bit_count()-off<=3 for w in words):want.add((mask,off))
    opts=set(count_options(tuple(range(7)),cols))
    assert opts==want=={(0,2),(127,2)}


@pytest.mark.skipif(shutil.which('g++') is None,reason='g++ required for native join')
def test_wide_shape_join_has_exact_scope_and_reports_hit_cap():
    d=8; pairs={p:1<<j for j,p in enumerate(combinations(range(d),2))}
    wide=tuple(range(7)); small=(0,7)
    target=sum(pairs[p] for p in combinations(wide,2))^pairs[small]
    hits,stats=shape_join(d,0,7,pairs,target,seconds=4)
    assert stats['shape_search_complete'] and stats['checked_by_arity'][7]==7
    assert any(set(h)=={wide,small} for h in hits)
    hits,stats=shape_join(d,0,7,dict.fromkeys(pairs,0),0,seconds=4,maximum_hits=7)
    assert not stats['shape_search_complete'] and len(hits)==7
    left,right=(0,2,3,4),(1,4,5,6)
    target=sum(pairs[p] for p in combinations(left,2))^sum(pairs[p] for p in combinations(right,2))
    hits,stats=shape_join(d,0,7,pairs,target,seconds=4,other_hub=1)
    assert stats['shape_search_complete'] and any(set(h)=={left,right} for h in hits)
