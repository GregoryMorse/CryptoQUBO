from collections import Counter
from itertools import combinations,combinations_with_replacement,product

import numpy as np

from scripts.probe_joint_shared_counter import affine_neighbors,pack,signed_neighbors,two_edit_shared


def test_signed_edits_are_unique_and_match_count_on_every_row():
    B = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    cols = tuple(map(pack,B.T))
    # Eight literals with repetitions. Correct deduplication matters
    # both for repeated input ports and opposite polarities.
    axes = (0,1,2,0,1,2,0,1)
    mask = 0b11001010
    old = tuple((j,mask>>k&1) for k,j in enumerate(axes))
    allowed = {(j,f) for j in range(B.shape[1]) for f in (0,1)}
    expected = {tuple(sorted((*old,d))) for d in allowed}
    for i in range(len(old)):
        shortened = (*old[:i],*old[i+1:])
        expected.add(tuple(sorted(shortened)))
        expected.update(tuple(sorted((*shortened,d))) for d in allowed)
    expected.remove(tuple(sorted(old)))
    got = set()
    for sig,observed,kind in signed_neighbors(axes,mask,cols,(1<<len(B))-1,'all'):
        assert sig not in got
        got.add(sig)
        assert len(sig)=={'drop':7,'swap':8,'insert':9}[kind]
        S = sum(B[:,j]^p for j,p in sig)
        assert observed==tuple(pack(S>>k&1) for k in (1,2,3))
    assert got==expected


def test_two_edits_are_generated_iff_they_share_a_requested_digit():
    B = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    cols = tuple(map(pack,B.T))
    full = (1<<len(B))-1
    axes = (0,1,2,0,1,2,0,1)
    signs = 0b00100101
    old = tuple((j,signs>>k&1) for k,j in enumerate(axes))
    opts = tuple(product(range(3),(0,1)))
    wanted = {pack(B[:,0]^B[:,1]),pack(B[:,2])}
    legit = wanted|{w^full for w in wanted}
    expected = {}
    for i,j in combinations(range(8),2):
        pre = tuple(v for k,v in enumerate(old) if k not in (i,j))
        for donor in combinations_with_replacement(opts,2):
            word = tuple(sorted((*pre,*donor)))
            if sum((Counter(old)&Counter(word)).values())!=6:
                continue
            S = sum(B[:,j]^p for j,p in word)
            d = tuple(pack(S>>k&1) for k in (1,2,3))
            if set(d)&legit:
                expected[word] = d
    actual = {w:d for w,d,_ in two_edit_shared(axes,signs,cols,full,wanted)}
    assert expected
    assert actual==expected


def test_affine_recoding_only_emits_valid_count_ranges():
    B = np.array(list(product((0,1),repeat=2)),dtype=np.int64)
    got = list(affine_neighbors((0,1),0,B))
    assert {(a,c) for (a,c),_,_ in got}=={(a,c) for a in range(-7,8) for c in range(16)
                                           if a and (a,c)!=(1,0) and 0<=2*a+c<=15}
    for (a,c),words,_ in got:
        n = a*B.sum(axis=1)+c
        assert words==tuple(pack(n>>k&1) for k in (1,2,3))
