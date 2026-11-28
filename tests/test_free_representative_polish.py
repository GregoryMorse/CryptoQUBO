import numpy as np
from scripts.polish_free_representative_leaf import complete_unit_groups,canonical_zero_chart,equal_weight_groups
from scripts.polish_streaming_fixed_leaf import side_residues
from sat_qubo.modular_qubo import qubo_energy


def test_complete_raw_groups_include_every_valid_expanded_word_once():
    L=(1,1,2,3);R=(1,2,2,3);m=7
    left,right=side_residues(L,m),side_residues(R,m)
    groups,semantics=complete_unit_groups(left,right,m)
    expected={i+(j<<len(L)) for i,a in enumerate(left) for j,b in enumerate(right) if a*b%m==1}
    actual=[int(w) for group in groups for w in group]
    assert len(actual)==len(set(actual)) and set(actual)==expected and len(semantics)==6
    for group,(a,b) in zip(groups,semantics):
        assert all(int(left[int(w)&15])==a and int(right[int(w)>>4])==b for w in group)


def test_column_sort_is_a_single_decoder_preserving_QUBO_permutation():
    L=(1,1,1,3);R=(2,2,3);n=len(L)+len(R);q=tuple((i*7)%11-5 for i in range(n*(n+1)//2+1));words=[21,99,7,65]
    new,mapped,order,groups=canonical_zero_chart(q,words,L,R,7)
    assert groups==[[0,1,2],[4,5]]
    for axes in groups:
        columns=[tuple(word>>j&1 for word in mapped) for j in axes]
        assert columns==sorted(columns)
    for word in range(1<<n):
        after=sum((word>>j&1)<<i for i,j in enumerate(order))
        assert qubo_energy(q,[word>>i&1 for i in range(n)])==qubo_energy(new,[after>>i&1 for i in range(n)])
        assert sum(w*(word>>i&1) for i,w in enumerate(L))%7==sum(w*(after>>i&1) for i,w in enumerate(L))%7
        assert sum(w*(word>>(len(L)+i)&1) for i,w in enumerate(R))%7==sum(w*(after>>(len(L)+i)&1) for i,w in enumerate(R))%7
