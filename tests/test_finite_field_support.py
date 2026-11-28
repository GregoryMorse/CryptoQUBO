from itertools import combinations
import copy
import numpy as np
import pytest
from compiler.finite_field_support import selected_readouts,span_cuts,verify_span_cut,containing_flat


def test_dependent_support_retains_all_readout_freedom():
    V=np.array([[1,0,1],[0,1,1],[1,1,2]])
    T=np.array([[1,2],[3,4],[4,1]])%5
    solved=selected_readouts(V,T,[0,1,2],5)
    assert solved['feasible']and solved['selected_rank']==2 and solved['nullspace'].shape==(1,3)
    for a in range(5):
        for b in range(5):
            W=solved['particular']+solved['nullspace'].T@np.array([[a,b]])
            assert np.array_equal(V@W%5,T)


def test_every_exact_flat_cut_preserves_every_spanning_support():
    V=np.array([[1,0,0,1,1,0],[0,1,0,1,0,1],[0,0,1,0,1,1]])
    T=np.array([[1,2],[2,1],[1,1]])%5
    supports=[list(S)for k in range(7)for S in combinations(range(6),k)]
    feasible=[S for S in supports if selected_readouts(V,T,S,5)['feasible']]
    for S in supports:
        if selected_readouts(V,T,S,5)['feasible']:assert not span_cuts(V,T,S,5);continue
        for cut in span_cuts(V,T,S,5):
            assert verify_span_cut(V,T,5,cut)
            assert all(set(F)&set(cut['resolving_dictionary_indices'])for F in feasible)


def test_tampered_flat_clause_is_rejected():
    V=np.eye(3,dtype=np.int64);T=np.array([[1],[1],[1]])
    cut=span_cuts(V,T,[0],7)[0]
    changed=copy.deepcopy(cut);changed['resolving_dictionary_indices']=[]
    with pytest.raises(ValueError,match='clause changed'):verify_span_cut(V,T,7,changed)


def test_containing_flat_is_independent_of_the_chosen_basis():
    V=np.array([[1,0,1,0],[0,1,1,0],[0,0,0,1]])
    first=containing_flat(V,[0,1],5);other=containing_flat(V,[0,2],5)
    assert first['annihilator']==other['annihilator']
    assert first['allowed_dictionary_indices']==[0,1,2]and first['rank']==2
