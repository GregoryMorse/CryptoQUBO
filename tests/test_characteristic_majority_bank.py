from itertools import combinations
from compiler.odd_count_characteristic import prepare,quotient_code
from compiler.characteristic_majority_bank import local_characteristic_majorities,finite_cover
from compiler.two_count_clique_linearization import pair_rows,clique


def test_all_physical_weight_three_masks_of_the_class_are_in_the_bank():
    q=[1 << i for i,_ in enumerate(combinations(range(6),2))]
    rows=pair_rows(q,6)
    p=prepare(q,6,[],clique(rows,56),[3])
    code=quotient_code(p,56)
    bank=local_characteristic_majorities(p,code)
    expected=[sum(1 << i for i in axes) for axes in combinations(range(6),3)
              if quotient_code(p,sum(1 << i for i in axes))==code]
    assert [r['mask'] for r in bank]==expected
    r=finite_cover(q,6,[],clique(rows,56),bank)
    assert r['minimum']==1 and r['selected'] is not None


def test_outside_local_bank_is_an_exact_limited_family_negative():
    q=[1,2,4]
    records=[dict(mask=7,form=[0,1,1,1])]
    r=finite_cover(q,3,[],1,records)
    assert r['status'].startswith('target_OUTSIDE')
    assert (r['dual']&1).bit_count()%2==1
    assert (r['dual']&7).bit_count()%2==0
