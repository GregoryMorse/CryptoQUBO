from itertools import combinations,product
import pytest
from compiler.paired_count_span import prepare,masks_and_selectors,difference_envelope
from compiler.two_count_clique_linearization import pair_rows,clique


@pytest.mark.parametrize('differences',[(3,),(3,5),(3,3),(3,5,6)])
def test_linear_family_exactly_matches_all_unrestricted_fixed_pair_masks(differences):
    n = 3
    q = [1 << i for i,_ in enumerate(combinations(range(n),2))]
    old = [1,6]
    target = 7
    rows = pair_rows(q,n)
    expected = set()
    for a in product(range(1 << n),repeat=len(differences)):
        for selected in range(4):
            value = 0
            word = selected << (n*len(a))
            for j,(mask,u) in enumerate(zip(a,differences)):
                value ^= clique(rows,mask)^clique(rows,mask^u)
                word |= mask << (n*j)
            for i,v in enumerate(old):
                if selected >> i & 1:
                    value ^= v
            if value == target:
                expected.add(word)
    f = prepare(q,n,old,target,differences)
    if not expected:
        assert f is None
        return
    actual = {f['particular']}
    for k in f['kernel']:
        actual |= {w^k for w in tuple(actual)}
    assert actual == expected
    for word in actual:
        masks,selected = masks_and_selectors(f,word)
        value = 0
        for mask in masks:
            value ^= clique(rows,mask)
        for i,v in enumerate(old):
            if selected >> i & 1:
                value ^= v
        assert value == target


def test_linear_filter_excludes_missing_signature_exactly_but_only_conditionally():
    assert prepare([1,2,4],3,[],4,(3,)) is None


def test_pair_grammar_rejects_unbounded_or_odd_differences():
    for difference in (0,1,8,3.0):
        with pytest.raises(ValueError):
            prepare([1,2,4],3,[],0,(difference,))


def test_difference_span_envelope_covers_every_pair_not_only_listed_differences():
    q = [1,2,4]
    rows = pair_rows(q,3)
    # 6 is NOT listed, but belongs to span(3,5).
    for u in (0,3,5,6):
        for a in range(8):
            target = clique(rows,a)^clique(rows,a^u)
            e = difference_envelope(q,3,[],target,(3,5))
            assert e['status'].startswith('target_IN')


def test_outside_envelope_dual_annihilates_all_possible_paired_cliques():
    q = [1,2,4]
    rows = pair_rows(q,3)
    e = difference_envelope(q,3,[],4,(3,))
    assert e['status'].startswith('target_OUTSIDE')
    for a in range(8):
        value = clique(rows,a)^clique(rows,a^3)
        assert (e['dual']&value).bit_count()%2 == 0
    assert (e['dual']&4).bit_count()%2 == 1
