from itertools import combinations
import pytest
from compiler.count_class_wing_geometry import prepare,all_differences,one_wing_class,wing_classes
from compiler.two_count_clique_linearization import pair_rows,clique,cross_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def fixture(wanted=0):
    n=6;q=[1 << i for i,_ in enumerate(combinations(range(n),2))]
    return prepare(q,n,[],wanted,[3,12],16)


def test_quadratic_class_envelope_equals_all_literal_class_values():
    p=fixture();literal=[clique(p['rows'],16^u) for u in all_differences(p)]
    exact=BinarySpan(tuple(literal))
    assert len(exact.basis)==p['envelope_rank']
    assert all(not exact.reduce(v)[0] for v in p['columns'])
    assert all(not p['H'].reduce(v)[0] for v in literal)


def test_one_wing_filter_matches_every_odd_anchor_and_replays_negative_duals():
    p=fixture();rows=p['rows'];n=p['width'];u=3
    labels=[]
    for r in range(1 << n):
        if r.bit_count()%2==1:
            labels.append(clique(rows,r)^clique(rows,r^u))
    for wanted in [0,1,3,7,13,19,*labels]:
        p['wanted']=wanted
        expected=any(not p['H'].reduce(wanted^v)[0] for v in labels)
        result=one_wing_class(p,u)
        assert result['feasible']==expected
        if not expected:assert result['dual']>0


def test_even_anchor_class_with_cancelled_differences_adds_nothing_outside_H():
    p=fixture();rows=p['rows']
    for r in range(64):
        if r.bit_count()%2:continue
        # Three pair differences sum to zero; all their anchors have one class.
        total=0
        for a,u in ((r,3),(r^12,12),(r^3,15)):
            total^=clique(rows,a)^clique(rows,a^u)
        assert not p['H'].reduce(total)[0]


def test_bad_spaces_and_outside_differences_fail_closed():
    p=fixture()
    with pytest.raises(ValueError):one_wing_class(p,48)
    with pytest.raises(ValueError):one_wing_class(p,0)
    q=[1 << i for i,_ in enumerate(combinations(range(6),2))]
    with pytest.raises(ValueError):prepare(q,6,[],0,[3,3],16)


def test_two_odd_wing_classes_match_exhaustive_pairs_including_equal_differences():
    p=fixture();rows=p['rows']
    labels={u:[clique(rows,r)^clique(rows,r^u) for r in range(64) if r.bit_count()%2]
            for u in (3,12)}
    for differences in ((3,3),(3,12)):
        attainable={p['H'].reduce(a^b)[0] for a in labels[differences[0]] for b in labels[differences[1]]}
        for wanted in (0,1,7,13,27,100):
            p['wanted']=wanted
            assert wing_classes(p,differences)['feasible']==(p['H'].reduce(wanted)[0] in attainable)
