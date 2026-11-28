import numpy as np
from itertools import combinations
import pytest
from scripts.search_recharted_all_fiber_energy import all_pair_domains,cut_features,cut_to_native_matrix
from scripts.polish_streaming_fixed_leaf import features
from scripts.verify_collective_release_rechart import verify_alias_census


def test_all_pair_domains_partition_complete_small_inverse_cube():
    # Exact signed-binary prefix interface with enough left digits to
    # represent every odd residue; complement shifts are both zero.
    case=dict(width=10,modulus=128,left_offset=1,right_offset=1,
              left_weights=(2,4,8,16,32,64,0,0,0,0),
              right_weights=(0,0,0,0,0,0,2,4,8,112),selected=())
    # Right prefix has an energy-free high digit; use only3 right bits
    # so each odd prefix mod16 is represented exactly once.
    case['width']=9;case['left_weights']=case['left_weights'][:9];case['right_weights']=case['right_weights'][:9]
    # A high-orbit core complements by (-16,16); preserve arithmetic.
    case['left_weights']=(2,4,8,16,32,48,0,0,0)
    domains,reps,census=all_pair_domains(case)
    mask=(1<<case['width'])-1
    actual={w for w in range(1<<case['width']) if
        ((1+sum(v*(w>>i&1) for i,v in enumerate(case['left_weights'])))%128)*
        ((1+sum(v*(w>>i&1) for i,v in enumerate(case['right_weights'])))%128)%128==1}
    emitted={w for domain in domains for a in domain for w in (a,mask^a)}
    assert emitted==actual and len(domains)==4 and census['valid_aliases_including_complements']==len(actual)
    assert verify_alias_census(case,domains,census)['pool_completeness_proved_by_cardinality']
    bad=list(domains);bad[0]=bad[0][1:]
    with pytest.raises(ValueError,match='subset-sum count'):verify_alias_census(case,bad,census)
    bad=list(domains);bad[0]=(*bad[0],bad[0][0])
    with pytest.raises(ValueError,match='duplicate native alias'):verify_alias_census(case,bad,census)


def test_cut_parameterization_equals_native_quadratic_and_is_complement_invariant():
    n=6;words=np.arange(1<<n,dtype=np.uint64);X=cut_features(words,n);T=cut_to_native_matrix(n)
    _,F=features(words,n)
    assert np.array_equal(F.astype(np.int64)@T,X)
    assert np.array_equal(X,cut_features(((1<<n)-1)^words,n))
    rng=np.random.default_rng(3);q=rng.integers(-4,5,F.shape[1])
    # Explicit symmetrization of ANY polynomial lands in the cut space.
    paired=(F.astype(np.int64)@q)+(F[::-1].astype(np.int64)@q)
    native=q.copy();native[:n]=0
    for k,(i,j) in enumerate(combinations(range(n),2)):
        native[i]-=q[n+k];native[j]-=q[n+k];native[n+k]=2*q[n+k]
    native[-1]=2*q[-1]+sum(q[:n])+sum(q[n:-1])
    assert np.array_equal(F.astype(np.int64)@native,paired)
