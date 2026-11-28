from itertools import product
from random import Random

import numpy as np

from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,add8,digit8,even_residual,neg8,planes8,projected_kernel,tangent8
from scripts.probe_three_bit_weighted_rewrite import first_witness,native_scores,paired_search,search,times8


def test_mod8_pivots_and_witnesses_against_exhaustive_ring():
    rng = Random(2712)
    for count in range(5):
        cols = np.asarray([[rng.randrange(8) for _ in range(3)] for _ in range(count)],
                          dtype=np.int64).reshape(count, 3)
        truth = {tuple(v) for v in np.asarray(list(product(range(8), repeat=count))) @ cols % 8}
        basis = Mod8Basis()
        for col in cols:
            basis.insert(planes8(col))
        reduce = basis.quotient()
        assert 2**sum(basis.ranks()) == len(truth)
        for v in product(range(8), repeat=3):
            p = planes8(np.asarray(v))
            assert add8(p, neg8(p)) == ZERO8
            r, w = basis.solve(p)
            assert (r == ZERO8) == (v in truth)
            assert (reduce(p) == ZERO8) == (v in truth)
            for col in cols:
                assert reduce(add8(p, planes8(col))) == reduce(p)
            if w is not None:
                assert tuple(np.asarray([digit8(w, i) for i in range(count)]) @ cols % 8) == v


def test_three_bit_translation_fringe_and_signed_orbit():
    for m in (16, 64, 256):
        L = np.arange(1, m, 2, dtype=np.int64)
        R = np.asarray([pow(int(l), -1, m) for l in L])
        B = (L[:, None] >> np.arange(m.bit_length()-1)) & 1
        tangent8(dict(L=L, R=R, B=B, modulus=m), 2**((m.bit_length()+2)//2))
        fix = -L*((L*R-1)//m) % 8
        assert len({int(x+m*t) for t in range(8) for x in L}) == 4*m
        for t in range(8):
            assert np.all(((L+m*t)*(R+m*(fix-t))) % (8*m) == 1)
    # This free-orbit proof stops at three high bits: 3^{-1}=11 mod 16.
    m = 16
    L, R = 3, pow(3, -1, 16*m)
    assert L*R % (16*m) == 1 and (L+m)*(R-m) % (16*m) != 1


def test_full_weighted_substitution_replaces_several_counts_at_once():
    import time
    a,b,c=((tuple([j,j+3]),0,0,1<<j) for j in range(3))
    merge=((0,1,2,3,4),0,1,7)
    target=(0,7,7)
    assert times8((7,0,0),6)==target
    fit,rounds=search((),target,[a,b,c],[merge],time.monotonic()+1)
    assert fit==[merge] and rounds[0]['best']==1
    _,w=first_witness((),fit,target)
    assert digit8(w,0)==6


def test_full_weighted_pair_repair_uses_opposite_quotient_classes():
    import time
    old=[((j,j+4),0,0,1<<j) for j in range(3)]
    x,y=((0,1,3),0,0,11),((2,3),0,0,12)
    target=(7,4,4)
    choice,row=paired_search((),target,old,[x,y],time.monotonic()+7)
    assert choice==[x,y] or choice==[y,x]
    assert row['best']==2 and row['complete_pairs']


def test_materialized_three_bit_block_matches_independent_native_cube():
    from itertools import combinations
    import pytest
    from compiler.affine_port_lift_certificate import verify
    from compiler.bounded_next_carry_profile import certified_chart
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
    from scripts.materialize_three_bit_tangent_leaf import materialize
    from scripts.probe_three_bit_weighted_rewrite import free_basis

    p=compile_shared_inverse_leaf(8); C=dict(certified_chart(p),modulus=8)
    B,L,R=(C[k] for k in ('B','L','R'));n=p['variables']
    cols,labels,K=free_basis(C)
    G=Mod8Basis();specs=[*labels]
    for q in cols:G.insert(q)
    for i,j in combinations(range(n),2):
        G.insert(planes8(B[:,i]&B[:,j]));specs.append(dict(kind='count',axes=(i,j),mask=0,offset=0))
    r,w=G.solve(planes8(-L*((L*R-1)//8)%8));assert r==ZERO8
    obj=materialize(p,[dict(s,weight=k) for i,s in enumerate(specs) if (k:=digit8(w,i))],K)
    proof=verify(obj)
    assert proof['unit_pairs']==32 and proof['all_zero_words']==verify_shared_leaf(obj)['all_zero_words']
    obj['right_offset']^=1
    with pytest.raises(ValueError,match='offset or decoder changed'):verify(obj)


def test_projected_kernel_agrees_with_brute_force_coefficient_words():
    F=Mod8Basis();free=[planes8(np.asarray([2,1,4])),planes8(np.asarray([0,0,4]))]
    for a in free:F.insert(a)
    q=F.quotient();A=[planes8(np.asarray(a)) for a in ((2,3,4),(2,4,6),(4,6,2))]
    truth=set()
    for w in product(range(8),repeat=len(A)):
        y=ZERO8
        for v,k in zip(A,w):y=add8(y,times8(v,k))
        if q(y)==ZERO8:truth.add(planes8(np.asarray(w)))
    K,k=projected_kernel(free,A)
    assert set(K)==truth and (1<<k)==len(truth)


def test_native_kernel_scores_match_scalar_minimum():
    from shutil import which
    import pytest
    if which('g++') is None:pytest.skip('native scoring requires g++')
    A=[(1,2,7),(7,4,1),(2,3,4),(3,6,5)]
    Q=[(1,6,5),(7,7,1),(2,2,6),(3,4,2)]
    for t,(got,i) in zip(Q,native_scores(A,Q)):
        scores=[int.bit_count(a|b|c) for a,b,c in (add8(t,v) for v in A)]
        assert got==min(scores)==scores[i]


def test_odd_state_conditioning_preserves_the_entire_even_solution_set():
    from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4
    A=np.asarray([[2,3,4],[4,5,4]]); p=np.asarray([1,4,1]); t=np.asarray([3,2,7])
    truth={tuple((s@A + k*p)%8) for s in map(np.asarray,product(range(8),repeat=2)) for k in (1,3,5,7)}
    z=even_residual([planes8(v) for v in A],[planes8(p)],planes8(t))
    assert z is not None
    wanted,_,free,odd=z; G=Mod4Basis()
    for v in [*(v for v,_ in free),*odd]:G.insert(v)
    for v in product(range(4),repeat=3):
        v=np.asarray(v); re=add4(wanted,neg4(planes8(v)[:2]))
        assert (G.solve(re)[0]==ZERO)==(tuple((t-2*v)%8) in truth)
