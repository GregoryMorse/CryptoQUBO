"""Exact four-XOR meet-in-the-middle with bounded pair buckets.

An XOR-linear random projection labels vectors; pair labels are the XOR of
their endpoint labels. Grouping endpoints generates only the pairs in the
desired bucket, so all unordered pairs are visited at most once, not once
per bucket. Bucket counts are computed exactly before allocation. A hard
deadline is never reported as a completed negative search.
"""
from itertools import combinations
from random import Random
import time


def bucket_design(vectors,maximum_pairs,*,seed=8192582):
    n=len(vectors);width=max((v.bit_length() for v in vectors),default=1);rng=Random(seed)
    for bits in range(0,13):
        for attempt in range(16):
            masks=tuple(rng.getrandbits(width) for _ in range(bits))
            labels=tuple(sum(((v&m).bit_count()&1)<<j for j,m in enumerate(masks)) for v in vectors)
            groups={}
            for i,label in enumerate(labels):groups.setdefault(label,[]).append(i)
            counts=[0]*(1<<bits)
            for a,ga in groups.items():
                counts[0]+=len(ga)*(len(ga)-1)//2
                for b,gb in groups.items():
                    if a<b:counts[a^b]+=len(ga)*len(gb)
            if sum(counts)!=n*(n-1)//2:raise ValueError('pair bucket census failed')
            if max(counts,default=0)<=maximum_pairs:
                return masks,groups,counts
    raise ValueError('finite linear bucket design did not meet the pair cap')


def pair_bucket(groups,bucket):
    if bucket==0:
        for group in groups.values():yield from combinations(group,2)
    else:
        for a,ga in groups.items():
            b=a^bucket
            if a<b and b in groups:
                for i in ga:
                    for j in groups[b]:yield (i,j) if i<j else (j,i)


def four_xor(vectors,target,*,maximum_pairs=1000000,deadline=None):
    vectors=tuple(vectors)
    if any(type(v) is not int or v<0 for v in (*vectors,target)) or not 16<=maximum_pairs<=2000000:
        raise ValueError('literal nonnegative vectors and finite pair cap required')
    masks,groups,counts=bucket_design(vectors,maximum_pairs)
    target_bucket=sum(((target&m).bit_count()&1)<<j for j,m in enumerate(masks))
    visited=0;peak=0;buckets_done=0
    def done(status):
        return dict(status=status,linear_bucket_bits=len(masks),pair_bucket_count=len(counts),
            total_unordered_pairs=len(vectors)*(len(vectors)-1)//2,pairs_visited=visited,
            buckets_completed=buckets_done,maximum_pair_bucket=max(counts,default=0),peak_pair_dictionary_entries=peak)
    for bucket in range(len(counts)):
        partner=bucket^target_bucket
        if bucket>partner:continue
        table={}
        for i,j in pair_bucket(groups,bucket):
            visited+=1
            if visited%8192==0 and deadline is not None and time.monotonic()>=deadline:
                return None,done('deadline_bucketed_four_search')
            value=vectors[i]^vectors[j]
            if partner==bucket:
                other=table.get(target^value)
                if other is not None:
                    answer=tuple(sorted(set((i,j)).symmetric_difference(other)))
                    if not answer and target:raise ValueError('invalid cancellation in XOR match')
                    return answer,done('bucketed_four_match')
            table.setdefault(value,(i,j));peak=max(peak,len(table))
            if len(table)>maximum_pairs:raise ValueError('precounted pair bucket exceeded its hard bound')
        if partner!=bucket:
            for i,j in pair_bucket(groups,partner):
                visited+=1
                if visited%8192==0 and deadline is not None and time.monotonic()>=deadline:
                    return None,done('deadline_bucketed_four_search')
                other=table.get(target^vectors[i]^vectors[j])
                if other is not None:
                    answer=tuple(sorted(set((i,j)).symmetric_difference(other)))
                    return answer,done('bucketed_four_match')
        buckets_done+=1 if partner==bucket else 2
    if visited!=len(vectors)*(len(vectors)-1)//2:raise ValueError('incomplete pair coverage at negative termination')
    return None,done('complete_bucketed_four_no_match')
