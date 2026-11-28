from itertools import combinations,product

import numpy as np

from scripts.probe_wide_counter_lift import local_sieve,pack,signed_image,wide_digits
from scripts.probe_dyadic_paired_paid_phase import accepted_pairs,replay_rule


def test_bit_sliced_wide_count_replays_all_signs():
    cube = np.array(list(product((0,1),repeat=8)),dtype=np.int64)
    cols = tuple(map(pack,cube.T))
    full = (1<<len(cube))-1
    for phase in range(256):
        s = (cube^[(phase>>i)&1 for i in range(8)]).sum(axis=1)
        assert wide_digits(cols,phase,full)==tuple(pack(s>>b&1) for b in (1,2,3))


def test_literal_normalization_preserves_count_on_degenerate_care_rows():
    c = (3,61,2,21,63,0,3,42)
    full = 63
    words,idx,flags = signed_image(c,full)
    for phase in range(256):
        p = sum(((phase>>k)&1)<<j for j,k in enumerate(idx))^flags
        assert wide_digits(c,phase,full)==wide_digits(words,p,full)


def test_local_sieve_fits_actual_eightfold_state_but_not_a_unit_quintic():
    cube = np.array(list(product((0,1),repeat=8)),dtype=np.int64)
    x = np.ones(len(cube),dtype=np.int64)
    w = tuple(range(8))
    sieve = local_sieve(cube,x,1+4096*cube.prod(axis=1))
    assert sieve(w,1)==1
    assert local_sieve(cube,x,1+4096*cube[:,:5].prod(axis=1))(w,1)==0


def test_ninth_literal_is_not_an_extra_paid_digit():
    cube = np.array(list(product((0,1),repeat=8)),dtype=np.int64)
    cols = tuple(map(pack,cube.T))
    full = (1<<len(cube))-1
    for k in range(len(cols)):
        for sign in (0,1):
            s = cube.sum(axis=1)+(cube[:,k]^sign)
            assert wide_digits((*cols,cols[k]),sign<<8,full)==tuple(pack(s>>b&1) for b in (1,2,3))


def test_paired_alias_bitset_join_matches_brute_fiber_coverage():
    b = []
    for r in range(3):
        for p in range(16):
            phases = [(p>>i)&1 for i in range(4)]
            b.append((*phases,r&1,r>>1,phases[0],phases[1]^(r&1)))
    b = np.array(b,dtype=np.int64)
    grid = np.arange(len(b)).reshape(3,16)
    expected = {}
    for free in combinations(range(4),2):
        fixed = tuple(i for i in range(4) if i not in free)
        for vals in product((0,1),repeat=2):
            for aliases in product(product(range(4,8),(False,True)),repeat=2):
                kept = []
                for r in range(3):
                    kept.append([p for p in range(16) if
                                 all(b[grid[r,p],j]==v for j,v in zip(fixed,vals)) and
                                 all(b[grid[r,p],i]==(b[grid[r,p],j]^f)
                                     for i,(j,f) in zip(free,aliases))])
                if all(kept):
                    expected[free,vals,aliases] = (tuple(p[0] for p in kept)
                                                   if max(map(len,kept))==1 else None)
    actual = {}
    for rule,choice in accepted_pairs(b,grid,tuple(range(4)),tuple(range(4,8))):
        key = rule['frozen_slots'],rule['fixed_values'],rule['aliases']
        actual[key] = None if choice is None else tuple(choice)
        if choice is not None:
            assert np.array_equal(replay_rule(b,grid,tuple(range(4)),rule),grid[np.arange(len(grid)),choice])
    assert actual==expected
