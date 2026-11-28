import numpy as np
import pytest
from sat_qubo.modular_cache import load_modular_cache
from scripts.probe_parent_weight_split import split_seed
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import features,side_residues


@pytest.mark.parametrize('split',[(0,),(2,),(0,2)])
def test_split_seed_has_exact_copy_penalty_identity_and_complete_unit_semantics(split):
    old=load_modular_cache()[3,1,False]
    seed=split_seed(3,old,split)
    width=len(seed['left_basis'])+len(seed['right_basis'])
    _bits,new=features(np.arange(1<<width),width)
    _oldbits,parent=features(np.arange(1<<(old[0]+old[1])),old[0]+old[1])
    expected=[]
    for word in range(1<<width):
        old_word=sum((word>>position & 1)<<i for i,position in enumerate(seed['parent_positions']))
        penalty=sum(((word>>a & 1)-(word>>b & 1))**2 for a,b in seed['copy_pairs'])
        expected.append(int(parent[old_word] @ np.asarray(old[6]))+penalty)
    assert np.array_equal(new @ np.asarray(seed['coefficients']),expected)
    assert not seed['auxiliary_bits']
    assert set(side_residues(seed['left_basis'],3))==set(range(3))
    assert verified_streaming_entry(seed)[2]['covered_semantics']==2


def test_split_grammar_does_not_hide_zero_radix_or_unbounded_auxiliaries():
    entry=load_modular_cache()[23,1,False]
    seed=split_seed(23,entry,(0,5))
    assert len(seed['left_basis'])+len(seed['right_basis'])==12
    assert all(0<w<23 for w in (*seed['left_basis'],*seed['right_basis']))
    assert verified_streaming_entry(seed)[2]['covered_semantics']==22
    with pytest.raises(ValueError):
        split_seed(23,entry,(0,1,2))
