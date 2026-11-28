from itertools import combinations
import numpy as np
import pytest
from scripts.probe_integer_bv_counterexamples import find_counterexample,scalar_counterexample


def test_signed_energy_and_modular_truth_match_small_complete_cubes():
    pytest.importorskip('z3');rng=np.random.default_rng(418)
    for n in (1,3,6):
        case=dict(width=n,modulus=8,left_offset=1,right_offset=1,
            left_weights=tuple(map(int,rng.integers(0,8,n))),right_weights=tuple(map(int,rng.integers(0,8,n))))
        for constant_only in (False,True):
            q=list(map(int,rng.integers(-3,4,n*(n+1)//2+1)))
            if constant_only:q=[0]*len(q);q[-1]=1
            bad=[w for w in range(1<<n) if scalar_counterexample(case,q,w)['violated']]
            result=find_counterexample(case,q,3)
            assert result['status']==('sat' if bad else 'unsat')
            assert not result['positive_QUBO_certificate'] and not result['external_UNSAT_proof_verified']
            if bad:assert result['counterexample']['word'] in bad


def test_known_equality_penalty_and_corrupted_constant():
    pytest.importorskip('z3')
    case=dict(width=3,modulus=8,left_offset=1,right_offset=1,left_weights=(2,0,0),right_weights=(0,2,0))
    q=[1,1,0,-2,0,0,0]
    assert find_counterexample(case,q,3)['status']=='unsat'
    q[-1]=-1
    assert find_counterexample(case,q,3)['counterexample']['violated']
    with pytest.raises(ValueError):find_counterexample(case,[float(v) for v in q],3)
    with pytest.raises(ValueError):find_counterexample(dict(case,modulus=7),q,3)
