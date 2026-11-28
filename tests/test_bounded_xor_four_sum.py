from itertools import combinations
from functools import reduce
from operator import xor
import random
import time
from scripts.bounded_xor_four_sum import four_xor,bucket_design,pair_bucket


def test_linear_pair_buckets_are_disjoint_complete_and_respect_precounted_cap():
    vectors=tuple(1<<j for j in range(24));masks,groups,counts=bucket_design(vectors,32)
    allpairs=[]
    for b,n in enumerate(counts):
        pairs=list(pair_bucket(groups,b));assert len(pairs)==n;allpairs.extend(pairs)
    assert len(allpairs)==len(set(allpairs))==24*23//2
    assert max(counts)<=32


def test_bucketed_four_sum_matches_brute_force_and_reconstructs_actual_XOR():
    rng=random.Random(582)
    for sample in range(12):
        vectors=tuple(rng.sample(range(1,1<<16),14));target=rng.randrange(1,1<<16)
        if sample%2==0:target=reduce(xor,vectors[:4],0)
        wanted=any(reduce(xor,(vectors[j] for j in indices),0)==target for indices in combinations(range(14),4))
        answer,d=four_xor(vectors,target,maximum_pairs=32,deadline=time.monotonic()+3)
        if answer is not None:
            assert len(answer) in (2,4) and reduce(xor,(vectors[j] for j in answer),0)==target
        else:
            assert not wanted and d['status']=='complete_bucketed_four_no_match'
            assert d['pairs_visited']==14*13//2


def test_four_independent_coordinates_are_found_with_tiny_pair_memory():
    vectors=tuple(1<<j for j in range(30));answer,d=four_xor(vectors,(1<<3)|(1<<7)|(1<<19)|(1<<25),maximum_pairs=32)
    assert set(answer)=={3,7,19,25} and d['peak_pair_dictionary_entries']<=32
