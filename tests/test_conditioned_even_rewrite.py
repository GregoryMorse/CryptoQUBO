from itertools import product
from random import Random
import shutil

import pytest

from compiler.two_bit_tangent_module import add4
from scripts.probe_conditioned_even_rewrite import matched_quartet_queries,range_windows,triple_rooms
from scripts.probe_three_bit_weighted_rewrite import native_scores


def test_all_signed_range_windows_match_care_set_scalar_truth():
    rng=Random(2722)
    for count in range(4,8):
        cases=list(product((0,1),repeat=count))
        for rows in (cases, [a for a in cases if sum(a) in range(1,5)],
                     [rng.choice(cases) for _ in range(27)]):
            cols=[sum(r[j]<<i for i,r in enumerate(rows)) for j in range(count)]
            for mask in range(1<<count):
                counts=[sum(b^(mask>>j&1) for j,b in enumerate(row)) for row in rows]
                truth=[(o,sum(((x-o)//2)<<i for i,x in enumerate(counts)))
                       for o in range(count-2) if min(counts)>=o and max(counts)<=o+3]
                assert range_windows(cols,(1<<len(rows))-1,tuple(range(count)),mask)==truth


@pytest.mark.skipif(shutil.which('g++') is None,reason='native scorer requires g++')
def test_native_mod4_scoring_does_not_count_a_carry_to_digit4():
    K=[(1,1),(7,7),(0,0),(2,5)];Q=[(1,0),(7,0),(0,7),(6,3)]
    score=native_scores([(*v,0) for v in K],[(*v,0) for v in Q],modulus=4)
    for w,(s,i) in zip(Q,score):
        scores=[(a|b).bit_count() for a,b in (add4(w,v) for v in K)]
        assert s==min(scores)==scores[i]


def test_same_low_triple_join_exactly_tracks_mod_four_carries():
    import time
    g={(3,0):[(0,)],(3,4):[(1,)],(0,7):[(2,)],(0,6):[(3,)],(4,0):[(4,)]}
    stats=dict(same_low_pairs=0,complete=True)
    got=list(triple_rooms(g,lambda x:x,time.monotonic()+1,stats))
    assert got==[((3,0),(3,4),(0,7))] and stats['complete']


def test_four_column_match_closes_two_different_same_low_pairs():
    import time
    from compiler.two_bit_tangent_module import ZERO
    keys=[(1,0),(1,2),(2,0),(2,1)] # distinct low groups, identical top sum 3
    groups={v:[(i,1,v)] for i,v in enumerate(keys)}
    stats=dict(complete=True,pair_bucket_clipped=False)
    queries=list(matched_quartet_queries(groups,lambda x:x,lambda x:ZERO if x==ZERO else None,
                                       (5,7),100,time.monotonic()+3,stats))
    assert len(queries)==1 and set(queries[0][0])==set(range(4)) and queries[0][1]==(5,7)
    assert stats['complete'] and stats['scored']==1
