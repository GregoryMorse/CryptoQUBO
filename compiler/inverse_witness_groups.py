"""Exact native inverse-witness groups, independent of a chosen zero section."""
import hashlib
import json
import math
from collections import Counter
import numpy as np


def census(chart):
    return _census(chart,maximum_variables=17)


def census_wide(chart):
    """Explicit20-port STREAMED semantic census; legacy17 guard unchanged."""
    return _census(chart,maximum_variables=20)


def _census(chart,*,maximum_variables):
    n,m=chart['variables'],chart['modulus']
    if maximum_variables not in(17,20)or not 1<=n<=maximum_variables or not 2<=m<=65536 or chart['target']!=1:
        raise ValueError('explicit small inverse-witness census profile required')
    for side in('left','right'):
        weights=chart[side+'_weights'];offset=chart[side+'_offset']
        if(len(weights)!=n or type(offset)is not int or not 0<=offset<m
                or any(type(w)is not int or not 0<=w<m for w in weights)):
            raise ValueError('literal complete affine decoder required')
    groups={}
    for start in range(0,1<<n,8192):
        words=np.arange(start,min(start+8192,1<<n),dtype=np.uint64)
        a=np.full(len(words),chart['left_offset'],dtype=np.int64)
        b=np.full(len(words),chart['right_offset'],dtype=np.int64)
        for i,(L,R)in enumerate(zip(chart['left_weights'],chart['right_weights'])):
            bits=((words>>i)&1).astype(np.int64)
            a+=L*bits;b+=R*bits
        a%=m;b%=m
        for at in np.flatnonzero(a*b%m==1):groups.setdefault(int(a[at]),[]).append(int(words[at]))
    expected={a for a in range(m)if math.gcd(a,m)==1}
    if set(groups)!=expected:raise ValueError('inverse decoder misses at least one unit group')
    rows=[groups[a]for a in sorted(groups)];sizes=list(map(len,rows))
    forced=sorted(g[0]for g in rows if len(g)==1)
    # Unit relabelling does not change the coefficient ANY problem. Preserve
    # the exact partition of original Boolean words, not its arithmetic names.
    partition=sorted(map(tuple,rows))
    key=hashlib.sha256(json.dumps(dict(variables=n,groups=partition),separators=(',',':')).encode()).hexdigest()
    return dict(unit_labels=sorted(groups),groups=rows,group_sizes=sizes,forced_zero_words=forced,
        unit_groups=len(rows),native_assignments=1<<n,valid_native_words=sum(sizes),
        ambiguous_unit_groups=sum(s>1 for s in sizes),singleton_unit_groups=len(forced),
        group_size_histogram={str(k):v for k,v in sorted(Counter(sizes).items())},
        log2_possible_sections=sum(math.log2(s)for s in sizes),exact_partition_key=key,
        scope='ALLoriginalnativeassignments;zerochartpreferencesNOTconstraints')
