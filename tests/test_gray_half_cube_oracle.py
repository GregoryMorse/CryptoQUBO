from itertools import combinations
import time
import numpy as np
import pytest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.search_offset_routed_inverse_leaf import offset_geometry


@pytest.mark.parametrize('n',[1,4,7,10])
def test_gray_oracle_matches_independent_integer_enumeration_and_old_oracle(n):
    rng=np.random.default_rng(413+n);m=17
    case=dict(width=n,modulus=m,left_offset=3,right_offset=5,
        left_weights=tuple(map(int,rng.integers(0,m,n))),right_weights=tuple(map(int,rng.integers(0,m,n))))
    q=tuple(map(int,rng.integers(-3,4,n*(n+1)//2+1)))
    gray_bad,gray=GrayHalfCubeOracle(case,batch=3).scan(q,exact=True,batch=2048)
    old_bad,old=HalfCubeOracle(case,batch=3).scan(q,exact=True,batch=2048)
    assert set(gray_bad)==set(old_bad)
    for field in ('status','assignments','minimum_energy','minimum_invalid_energy','all_zero_words'):
        assert gray[field]==old[field]
    assert gray['maximum_energy_batch_rows']<=262144
    assert gray['integer_arithmetic']
    expected_bad=set();expected_zero=[]
    for word in range(1<<n):
        bits=[word>>i&1 for i in range(n)]
        energy=q[-1]+sum(v*b for v,b in zip(q[:n],bits))
        energy+=sum(v*bits[i]*bits[j] for (i,j),v in zip(combinations(range(n),2),q[n:-1]))
        left=(3+sum(v*b for v,b in zip(case['left_weights'],bits)))%m
        right=(5+sum(v*b for v,b in zip(case['right_weights'],bits)))%m
        if energy<int(left*right%m!=1):expected_bad.add(word)
        if energy==0:expected_zero.append(word)
    assert set(gray_bad)==expected_bad and gray['all_zero_words']==expected_zero
    real_bad,real=GrayHalfCubeOracle(case,batch=3).scan(np.asarray(q)/2,batch=2048)
    old_real_bad,old_real=HalfCubeOracle(case,batch=3).scan(np.asarray(q)/2,batch=2048)
    assert set(real_bad)==set(old_real_bad) and real['minimum_energy']==old_real['minimum_energy']


def test_gray_deadline_and_integer_point_guards_fail_closed():
    case=dict(width=4,modulus=16,left_offset=1,right_offset=1,left_weights=(2,4,8,0),right_weights=(0,0,0,2))
    oracle=GrayHalfCubeOracle(case)
    q=[0]*11
    bad,audit=oracle.scan(q,exact=True,deadline=time.monotonic()-1)
    assert bad is None and audit['status']=='verification_timeout'
    with pytest.raises(ValueError):oracle.scan([.5]+q[1:],exact=True)
    with pytest.raises(ValueError):GrayHalfCubeOracle(dict(case,width=31))


def test_early_counterexamples_never_masquerade_as_a_positive_full_cube():
    n=12
    case=dict(width=n,modulus=16,left_offset=1,right_offset=1,
        left_weights=(2,4,8,0,0,0,0,0,0,0,0,0),right_weights=(0,0,0,2,4,8,0,0,0,0,0,0))
    q=[0]*(n*(n+1)//2+1)
    oracle=GrayHalfCubeOracle(case)
    bad,audit=oracle.scan(q,exact=True,batch=16,early_violations=True)
    assert len(bad)==16 and audit['status']=='violated' and audit['assignments']<1<<n
    assert audit['early_counterexample_return'] and not audit['complete_cube_scanned']
    q[-1]=1
    bad,audit=oracle.scan(q,exact=True,batch=16,early_violations=True)
    assert not bad and audit['status']=='verified' and audit['assignments']==1<<n


def test_frontier_geometry_requires_explicit_opt_in_and_preserves_all_counted_ports():
    with pytest.raises(ValueError):offset_geometry(4096)
    case=offset_geometry(4096,frontier=True)
    assert case['width']==30 and len(case['seed'])==466
    oracle=GrayHalfCubeOracle(case)
    assert len(oracle.lb)==len(oracle.rb)==32768
    assert oracle.batch*len(oracle.lb)<=262144
    with pytest.raises(ValueError):offset_geometry(4096,extra_coordinates='first',frontier=True)
