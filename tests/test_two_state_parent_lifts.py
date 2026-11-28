import numpy as np
import pytest
from scripts.scan_two_state_parent_lifts import (
    gate_polynomial,two_state_frame,technology_seeds,conditional_words,high_carry_tables,candidate_case,
)
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_aggregate_inverse_radix import known_small_source
from scripts.search_free_parent_semantic_cell import exact_audit


@pytest.mark.parametrize('arity,mask',[(2,m) for m in range(4)]+[(3,m) for m in range(8)])
def test_technology_domain_gadgets_are_exact_on_the_entire_cube(arity,mask):
    n=arity+1;_,a=features(np.arange(1<<n,dtype=np.uint64),n)
    q=gate_polynomial(n,tuple(range(arity)),arity,mask)
    bits=a[:,:n].astype(np.int64)
    signed=bits[:,:arity]^np.asarray([(mask>>j)&1 for j in range(arity)])
    truth=(signed.sum(axis=1)>=2 if arity==3 else np.all(signed,axis=1))
    energy=a@np.asarray(q)
    assert np.all(energy>=0) and np.array_equal(energy==0,bits[:,arity]==truth)


@pytest.mark.parametrize('r,lift_mask',[(8,3),(9,0)])
def test_two_state_model_reproduces_known512_and1024_cells(r,lift_mask):
    parent,q,audit=parent_seed(r);frame=two_state_frame(parent,q,audit)
    seed=next(s for s in technology_seeds(frame,'common_pair') if s['mask']==0)
    carry=high_carry_tables(parent,frame)[lift_mask]
    case,words,correct=candidate_case(parent,frame,seed,lift_mask,carry)
    known=known_small_source(case)
    assert known is not None
    exact_audit(case,known)
    _,matrix=features(words,case['n']);energy=matrix@np.asarray(known)
    assert np.all(energy[correct]==0) and np.all(energy[~correct]>=1)
    assert len(words)==4*len(audit['zero_words'])
    assert case['legacy_variables']==2*r+parent['s']+4


def test_simultaneous_output_complement_is_removed_only_when_it_preserves_decoder():
    parent,q,audit=parent_seed(10);frame=two_state_frame(parent,q,audit)
    seeds=list(technology_seeds(frame,'common_pair'))
    assert len(seeds)==4
    keys=[min(s['truth'].tobytes(),(~s['truth']).tobytes()) for s in seeds]
    assert len(set(keys))==len(keys)
    for seed in seeds:
        words=conditional_words(frame,seed)
        assert len(set(map(int,words)))==len(words)
