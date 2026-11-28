from itertools import combinations,product
import pytest
from compiler.count_pair_span_lifting import basis_with_sum,prepare,scout
from compiler.two_count_clique_linearization import pair_rows,clique
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def test_every_nonzero_sum_has_an_invertibly_changed_basis():
    for k in range(1,5):
        basis=[1^(1 << (i+1)) for i in range(k)]
        for code in range(1,1 << k):
            changed=basis_with_sum(basis,code);wanted=total=0
            for i,u in enumerate(basis):
                if code >> i & 1:wanted^=u
            for u in changed:total^=u
            assert total==wanted and len(BinarySpan(changed).basis)==k


def test_sum_census_matches_all_independent_bases_and_all_odd_anchors():
    n=4;q=[1 << i for i,_ in enumerate(combinations(range(n),2))]
    rows=pair_rows(q,n);odd=[x for x in range(16) if x.bit_count()%2]
    achievable=set()
    for u,v in ((3,12),(3,15),(12,3),(12,15),(15,3),(15,12)):
        for a,b in product(odd,repeat=2):
            achievable.add(clique(rows,a)^clique(rows,a^u)^clique(rows,b)^clique(rows,b^v))
    for wanted in range(64):
        result=scout(prepare(q,n,wanted,[3,12]))
        assert bool(result['feasible_sums'])==(wanted in achievable)
        assert result['tested_nonzero_sums']==3
        for case in result['cases']:
            if case['linear_feasible']:
                value=0
                for mask in case['odd_count_masks']:value^=clique(rows,mask)
                assert value==wanted
            else:assert case['dual']>0


def test_dependent_odd_or_unbounded_pair_spans_fail_closed():
    q=[1 << i for i,_ in enumerate(combinations(range(4),2))]
    for basis in ([3,3],[1],[0]):
        with pytest.raises(ValueError):prepare(q,4,0,basis)
    with pytest.raises(ValueError):basis_with_sum([3,12],0)
