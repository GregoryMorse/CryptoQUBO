from itertools import product,combinations
import pytest
from compiler.partial_root_cover import partial_root_cell,verify_cover,extract_output_partial_roots


def test_three_partial_roots_share_one_AND_output():
    forms=((1,-1,-1),(1,-1,0),(1,0,-1));inputs=list(product((0,1),repeat=2));targets=[a*b for a,b in inputs]
    assert partial_root_cell(forms)==(0,0,3,1,-2,-2,0)
    proof=verify_cover(forms,inputs,targets)
    assert proof['new_output_variables']==1 and proof['minimum_wrong_output_energy']==1
    with pytest.raises(ValueError):verify_cover(forms[:2],inputs,targets)


def test_majority_cover_and_full_native_boolean_nonnegativity():
    forms=[]
    for i,j in combinations(range(3),2):forms.append((1,*(int(k!=i and k!=j)-1 for k in range(3))))
    inputs=list(product((0,1),repeat=3));targets=[int(sum(row)>=2)for row in inputs]
    proof=verify_cover(forms,inputs,targets);assert proof['integer_root_summands']==3
    q=partial_root_cell(forms);n=4
    for bits in product((0,1),repeat=n):
        energy=q[-1]+sum(a*b for a,b in zip(q,bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(n),2),q[n:-1]))
        assert energy>=0
    # The unreduced integer-root identity is global over integers;the
    # Boolean-reduced coefficient vector is only for native Boolean bits.
    for bits in product(range(-1,3),repeat=n):
        values=[form[0]+sum(a*b for a,b in zip(form[1:],bits[:-1]))+bits[-1]for form in forms]
        assert sum(t*(t-1)//2 for t in values)>=0


def test_output_root_stripping_removes_parent_terms_and_common_scale():
    # q=2root(1+a-d-h)+root(1+b-c-d). The second root carries no h.
    q=(2,1,0,0,0,0,0,-2,-2,-1,-1,0,1,0,2,0)
    rows=list(product((0,1),repeat=5));pairs=tuple(combinations(range(5),2))
    zeros=[row for row in rows if q[-1]+sum(a*b for a,b in zip(q,row))+sum(v*row[i]*row[j]for(i,j),v in zip(pairs,q[5:-1]))==0]
    extracted=extract_output_partial_roots(q,[row[:-1]for row in zeros],[row[-1]for row in zeros])
    assert len(extracted)==1
    root=extracted[0]
    assert root['source_output_gcd']==2 and root['coefficient_max']==1 and root['native_active_variables']==3
    assert root['form']==(0,-1,0,0,1)
