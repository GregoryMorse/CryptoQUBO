"""Deterministic two-output graphs from pairs of verified CUT7 facets.

This is a deliberately FINITE positive technology enrichment, not a claim
that every six-variable graph needs only two facets. The existing complete
116764-facet cache is reused. Port-preserving literal symmetry reduces the
first facet; literal input variants of every resulting graph are restored.
Output NOTs/swaps do not change the integer-affine output span. Explicit
integer HNF identities, not floating ranks, justify span deduplication.
Every emitted graph polynomial is checked on all64 native assignments.
"""
from collections import deque
from itertools import combinations
from math import gcd
import numpy as np
from compiler.zero_field_relation_cells import material,scalar

ALL=(1<<64)-1
LOW=(1<<16)-1
NONROOT=(1,4,6,7,8)


def truth_table(code):
    if type(code)is not int or not 0<=code<1<<32:
        raise ValueError('six-native four-input/two-output graph code required')
    return np.asarray([[(code>>(2*x))&1,(code>>(2*x+1))&1]for x in range(16)],dtype=np.int64)


def graph_mask(code):
    return sum(1<<(x+16*(code>>(2*x)&3))for x in range(16))


def code_from_mask(mask):
    parts=[mask>>(16*y)&LOW for y in range(4)]
    if((parts[0]|parts[1]|parts[2]|parts[3])!=LOW
            or any(parts[i]&parts[j]for i,j in combinations(range(4),2))):
        raise ValueError('one and only one output pair on every input required')
    return sum(next(y for y in range(4)if parts[y]>>x&1)<<(2*x)for x in range(16))


def literal_map(mask,operation):
    """Exact64-bit word permutation, using precomputed bit masks."""
    low,high,shift=operation
    return(mask&~(low|high))|((mask&low)<<shift)|((mask&high)>>shift)


def operations(*,inputs_only=False):
    result=[]
    for i,j in([(0,1),(1,2),(2,3)]if inputs_only else[(0,1),(1,2),(2,3),(4,5)]):
        low=sum(1<<w for w in range(64)if(w>>i&1)and not(w>>j&1))
        high=sum(1<<w for w in range(64)if not(w>>i&1)and(w>>j&1))
        result.append((low,high,(1<<j)-(1<<i)))
    for i in((0,)if inputs_only else(0,4)):
        low=sum(1<<w for w in range(64)if not(w>>i&1));result.append((low,ALL^low,1<<i))
    return result


def facet_representatives(Q,Z):
    masks=list(map(int,Z));index={m:i for i,m in enumerate(masks)}
    if len(index)!=len(masks):raise ValueError('distinct primitive facets must have distinct zero sets')
    remaining=set(masks);result=[];ops=operations()
    quality=lambda i:(max(map(abs,map(int,Q[i]))),int(np.count_nonzero(Q[i])),int(np.abs(Q[i]).sum()),i)
    while remaining:
        first=min(remaining);remaining.remove(first);queue=deque([first]);members=[index[first]]
        while queue:
            mask=queue.popleft()
            for op in ops:
                changed=literal_map(mask,op)
                if changed not in index:raise ValueError('published facet cache is not closed under port literal symmetry')
                if changed in remaining:
                    remaining.remove(changed);queue.append(changed);members.append(index[changed])
        result.append(dict(representative=min(members,key=quality),orbit_size=len(members)))
    if sum(r['orbit_size']for r in result)!=len(Q):raise ValueError('facet port-orbit partition lost cells')
    return result


def pair_graph_seeds(Q,Z,families,reps,*,deadline=None):
    import time
    found={};pairs=0;visited=0
    for row in reps:
        if deadline is not None and time.monotonic()>=deadline:break
        first=row['representative'];both=Z&Z[first]
        chunks=[(both>>np.uint64(16*y))&np.uint64(LOW)for y in range(4)]
        good=(chunks[0]|chunks[1]|chunks[2]|chunks[3])==np.uint64(LOW)
        for i,j in combinations(range(4),2):good&=(chunks[i]&chunks[j])==0
        for second in map(int,np.flatnonzero(good)):
            pairs+=1;mask=int(both[second]);code=code_from_mask(mask)
            q=[int(a)+int(b)for a,b in zip(Q[first],Q[second])];d=gcd(*q)or 1;q=[v//d for v in q]
            score=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)),first,second)
            old=found.get(code)
            if old is None or score<old['score']:
                found[code]=dict(code=code,coefficients=q,facet_ids=[first,second],divisor=d,score=score,
                    nonroot_families=sorted({int(families[i])for i in(first,second)if int(families[i])in NONROOT}))
        visited+=1
    return found,dict(facet_port_orbits=len(reps),orbits_visited=visited,all_seed_orbits_visited=visited==len(reps),
                     native_facet_pairs_tested=visited*len(Q),deterministic_seed_pairs=pairs,distinct_seed_graphs=len(found))


def verify_graph(code,q):
    F=truth_table(code);zero=0;gap=None
    for w in range(64):
        e=scalar(q,6,w);valid=(w>>4)==int(F[w&15,0]+2*F[w&15,1])
        if e<0 or(e==0)!=valid:raise ValueError('six-native graph failed a complete integer cube check')
        if valid:zero+=1
        else:gap=e if gap is None else min(gap,e)
    return dict(native_assignments=64,graph_zero_words=zero,invalid_gap=gap)


def input_orbit(seed):
    """Restore every input permutation/NOT; output transforms are span-free."""
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    start=graph_mask(seed['code']);queue=deque([(start,seed['coefficients'])]);seen={start};ops=operations(inputs_only=True)
    while queue:
        mask,q=queue.popleft();yield code_from_mask(mask),q
        for at,op in enumerate(ops):
            changed=literal_map(mask,op)
            if changed in seen:continue
            aliases=[(i,0,1)for i in range(6)]
            if at<3:aliases[at],aliases[at+1]=aliases[at+1],aliases[at]
            else:aliases[0]=(0,1,-1)
            new=list(map(int,restrict_coefficients(q,aliases,6)))
            seen.add(changed);queue.append((changed,new))


def enrich(seeds,existing_ids,*,deadline=None):
    import time
    groups={};seen=set();processed=0;checked=0
    for seed in seeds.values():
        if deadline is not None and time.monotonic()>=deadline:break
        complete=True
        for code,q in input_orbit(seed):
            if deadline is not None and time.monotonic()>=deadline:complete=False;break
            if code in seen:continue
            seen.add(code);row=material(code,q,truth_table=truth_table(code));checked+=1
            if row['key']in existing_ids:continue
            old=groups.get(row['key'])
            if old is None or row['score']<old['score']:
                groups[row['key']]=row
        if not complete:break
        processed+=1
    entries=[]
    for key,row in sorted(groups.items()):
        q=row['q'];entries.append(dict(id=key,graph_code=row['code'],coefficients=q,variables=6,input_variables=4,
            new_output_variables=2,maxQ=max(map(abs,q)),nnz=sum(v!=0 for v in q),L1=sum(map(abs,q)),
            integer_carry_lattice_basis=[[int(v)for v in line]for line in row['B'].tolist()],
            verification=verify_graph(row['code'],q)))
    return entries,dict(seed_graphs_processed=processed,all_seed_input_orbits_processed=processed==len(seeds),
        literal_graphs_visited=checked,new_integer_affine_classes=len(entries),old_class_ids_skipped=len(existing_ids))
