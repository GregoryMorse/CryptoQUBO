from itertools import combinations
import pytest
from compiler.count_enrichment_spaces import pairs,transport
from compiler.count_class_wing_geometry import prepare as classes
from compiler.count_wing_rank_factor import prepare,greedy_point
from compiler.two_count_clique_linearization import cross_columns


def fixture():
    n=6;q=[1 << i for i,_ in enumerate(combinations(range(n),2))]
    p=classes(q,n,[],0,[3,12],16);t=prepare(p)
    u=p['basis'][0];d=t['even_basis'][0];value=0
    for i,col in enumerate(cross_columns(p['rows'],u)):
        if d >> i & 1:value^=col
    p['wanted']=value
    return q,p,prepare(p),u,d,value


def test_two_extensions_are_canonical_mod_source_and_parent_interchange():
    a=pairs([3],[5,9,12,6,10])
    b=pairs([3],[10,6,12,9,5,5])
    assert a==b
    assert len({tuple(r['quotient_space_nonzero']) for r in a})==len(a)
    assert all(len(set(r['quotient_space_nonzero']))==3 for r in a)


def test_exact_point_transport_absorbs_an_admitted_anchor_factor():
    q,p,t,u,d,value=fixture();old=greedy_point(t)
    enlarged=classes(q,6,[],value,[*p['basis'],d],16);new=prepare(enlarged)
    word=transport(new,old['wing_factors'])
    assert new['target']==0
    assert greedy_point(new,seed_words=[word])['rank_upper_bound']==0


def test_parent_rank_point_is_a_verified_warm_start_in_same_frame():
    _,_,t,_,_,_=fixture();old=greedy_point(t)
    word=transport(t,old['wing_factors'])
    assert word==old['matrix_word']
    assert greedy_point(t,seed_words=[word])['rank_upper_bound']<=old['rank_upper_bound']


def test_foreign_target_and_odd_or_outside_physical_factors_fail_closed():
    _,_,t,u,d,_=fixture()
    with pytest.raises(ValueError):transport(t,[dict(difference=u,even_anchor_offset=1)])
    with pytest.raises(ValueError):transport(t,[dict(difference=d,even_anchor_offset=u)])
    with pytest.raises(ValueError):greedy_point(t,seed_words=[0])
