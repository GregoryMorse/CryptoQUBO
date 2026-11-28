"""Invert a distinct local subset-sum cube over two residue readouts.

For a proposed direction v each vertex belongs to one of the pairs
(base,base+v). In an odd-order group the directed v-neighbor graph is
a union of paths and odd cycles. A full injective cube requires a perfect
matching; on each path it is unique, and a whole odd cycle is impossible.
This gives an exact finite decoder test independent of a QUBO separator.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations


def add(a,b,m):return ((a[0]+b[0])%m,(a[1]+b[1])%m)


def sub(a,b,m):return ((a[0]-b[0])%m,(a[1]-b[1])%m)


def canonical_difference(a,b,m):return min(sub(a,b,m),sub(b,a,m))


def pair_bases(points,v,m):
    """Unique perfect matching's oriented origins, or None."""
    unseen=set(points);roots=[q for q in points if sub(q,v,m) not in unseen];base=[]
    for q in roots:
        while q in unseen:
            r=add(q,v,m)
            if r not in unseen:return None
            unseen.remove(q);unseen.remove(r);base.append(q);q=add(r,v,m)
    # All translation cycles have odd order in the supported groups.
    return tuple(sorted(base)) if not unseen else None


@lru_cache(maxsize=8192)
def _recover_normalized(shape,dimension,m):
    if dimension==0:return ((0,0),())
    spectrum=Counter(canonical_difference(a,b,m) for a,b in combinations(shape,2))
    for v,count in sorted(spectrum.items(),key=lambda record:(-record[1],record[0])):
        if count<len(shape)//2:break
        base=pair_bases(shape,v,m)
        if base is None:continue
        r=recover_cube(base,dimension-1,m)
        if r is not None:return r[0],tuple(sorted((*r[1],v)))
    return None


def recover_cube(points,dimension,m):
    """Recover a normalized generator set if feasible.

    Existence, not uniqueness, is the completeness guarantee. The chosen
    normalized sign/axis gauge is deterministic. Other feasible decompositions
    are not pruned on a claim about their quadratic-energy behavior.
    """
    shape=tuple(sorted(set(points)))
    if (type(m) is not int or not 3<=m<=4095 or m%2==0 or type(dimension) is not int
            or not 0<=dimension<=5 or len(shape)!=1<<dimension
            or any(not all(type(x) is int and 0<=x<m for x in well) or len(well)!=2 for well in shape)):
        raise ValueError('complete distinct bounded odd-modulus cube required')
    anchor=shape[0];normal=tuple(sorted(sub(q,anchor,m) for q in shape))
    result=_recover_normalized(normal,dimension,m)
    if result is None:return None
    return add(result[0],anchor,m),result[1]


def encoded_points(origin,weights,m):
    if not 0<=len(weights)<=6:raise ValueError('at most six local radix columns required')
    states=[origin]
    for v in weights:states += [add(w,v,m) for w in states]
    return states


def two_hole_completions(points,dimension,m):
    """Complete centrally symmetric 2**d-2 support using an exact census.

    An injective cube's reflection fixes its center but not any vertex.
    Reflecting a candidate support about the unknown new center is the same
    as shifting it by delta from a known center; their union must fit. With
    an unfilled antipodal pair, at least one missing vertex neighbors an
    observed vertex (d>=2). Its axis appears >=2**(d-1)-2 times as a pair
    difference; enumerate only these directions. The d=2 no-pair threshold
    needs arbitrary directions and is deliberately out of scope.
    """
    S=set(points); goal=1<<dimension
    if (not 3<=dimension<=5 or not 3<=m<=4095 or m%2==0 or len(S)!=goal-2
            or any(len(w)!=2 or any(type(v)is not int or not 0<=v<m for v in w) for w in S)):
        raise ValueError('two missing points in a bounded odd-modulus cube required')
    a=min(S)
    center2=next((c for q in sorted(S) for c in [add(a,q,m)]
                  if {sub(c,z,m) for z in S}==S and all(add(z,z,m)!=c for z in S)),None)
    if center2 is None:return
    differences=Counter(canonical_difference(a,b,m) for a,b in combinations(sorted(S),2))
    deltas=[(0,0)]
    for direction,count in sorted(differences.items()):
        if count>=len(S)-2:deltas.extend((direction,sub((0,0),direction,m)))
    # A missing vertex always has an observed neighbor on some generator
    # axis, since only two vertices are missing and d>=3.
    near={add(z,d,m) for z in S for v,count in differences.items() if count>=goal//2-2
          for d in (v,sub((0,0),v,m))}-S
    seen=set()
    for delta in deltas:
        U=S|{add(z,delta,m) for z in S}
        if len(U)>goal or len(U)&1:continue
        if len(U)==goal:candidates=[U]
        else:
            c=add(center2,delta,m)
            candidates=[]
            for x in sorted(near):
                y=sub(c,x,m)
                if x!=y and y not in U:candidates.append(U|{x,y})
        for pod in candidates:
            key=tuple(sorted(pod))
            if key in seen:continue
            seen.add(key)
            result=recover_cube(key,dimension,m)
            if result is not None:yield result


def project_block(leaf,zeros,axes,origin,new_weights):
    """Change both offsets and preserve the two port values of every old zero."""
    n,m=leaf['variables'],leaf['modulus'];axes=tuple(axes)
    if (not 2<=len(axes)<=6 or len(new_weights)!=len(axes)-1 or len(set(axes))!=len(axes)
            or any(type(i)is not int or not 0<=i<n for i in axes)):
        raise ValueError('bounded coordinate compression block required')
    rest=tuple(i for i in range(n) if i not in axes)
    local=[(leaf['left_weights'][i],leaf['right_weights'][i]) for i in axes]
    old_pts=encoded_points((0,0),local,m);new_pts=encoded_points(origin,new_weights,m)
    table={p:w for w,p in enumerate(new_pts)}
    if len(table)!=1<<len(new_weights):raise ValueError('injective replacement cube required')
    selected=[]
    for word in zeros:
        if type(word)is not int or not 0<=word<1<<n:raise ValueError('invalid source witness word')
        code=sum((word>>i&1)<<j for j,i in enumerate(axes))
        if old_pts[code] not in table:raise ValueError('retained local contribution was not represented')
        outer=sum((word>>i&1)<<j for j,i in enumerate(rest))
        selected.append(outer | (table[old_pts[code]]<<len(rest)))
    child=dict(modulus=m,target=1,variables=len(rest)+len(new_weights),auxiliary_bits=0)
    for side,s in enumerate(('left','right')):
        child[s+'_offset']=(leaf[s+'_offset']+origin[side])%m
        child[s+'_weights']=[leaf[s+'_weights'][i] for i in rest]+[v[side] for v in new_weights]
    return child,tuple(sorted(set(selected)))


def exact_fiber_energy(leaf,axes,origin,new_weights,*,max_table_bits=17):
    """Try to retain the exact minimum of the inherited energy over each fiber."""
    import numpy as np
    from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector

    n,m=leaf['variables'],leaf['modulus'];block=set(axes)
    if (not 2<=n<=64 or not 2<=len(block)==len(axes)<=6 or len(new_weights)!=len(axes)-1
            or any(type(i)is not int or not 0<=i<n for i in axes) or not 1<=max_table_bits<=18):
        raise ValueError('bounded exact local fiber table required')
    old=[(leaf['left_weights'][i],leaf['right_weights'][i]) for i in axes]
    old_states=encoded_points((0,0),old,m);new_states=encoded_points(origin,new_weights,m)
    groups={p:[] for p in new_states}
    if len(groups)!=1<<len(new_weights):raise ValueError('distinct replacement codes required')
    for i,p in enumerate(old_states):
        if p in groups:groups[p].append(i)
    if any(not g for g in groups.values()):raise ValueError('replacement code has no original fiber')
    C,L,P=_zero_auxiliary_terms(leaf['coefficients'],n)
    boundary=sorted({b if a in block else a for (a,b),v in P.items() if v and ((a in block)^(b in block))})
    k=len(boundary);s=len(new_weights);count=k+s
    if count>max_table_bits:return dict(status='exact_fiber_table_budget',boundary=boundary)
    if sum(map(abs,leaf['coefficients']))>=1<<46:raise ValueError('bounded integer coefficient range required')
    old_index={i:j for j,i in enumerate(axes)};slots={i:j for j,i in enumerate(boundary)}
    X=(np.arange(1<<len(axes),dtype=np.int64)[:,None]>>np.arange(len(axes)))&1
    first=X@np.asarray([L[i] for i in axes],dtype=np.int64)
    cross=np.zeros((len(axes),k),dtype=np.int64)
    for (a,b),w in P.items():
        if not w:continue
        if a in block and b in block:first+=w*X[:,old_index[a]]*X[:,old_index[b]]
        elif a in block:cross[old_index[a],slots[b]]=w
        elif b in block:cross[old_index[b],slots[a]]=w
    B=(np.arange(1<<k,dtype=np.int64)[:,None]>>np.arange(k))&1
    old_table=first[:,None]+(X@cross)@B.T
    table=np.concatenate([np.min(old_table[g,:],axis=0) for g in groups.values()])
    indices=np.arange(1<<count,dtype=np.int64)
    for j in range(count):
        high=indices>>j&1==1;table[high]-=table[indices[high]^(1<<j)]
    rest=[i for i in range(n) if i not in block];R={i:j for j,i in enumerate(rest)};new_n=len(rest)+s
    lin=[L[i] for i in rest]+[0]*s;pairs={(R[i],R[j]):w for (i,j),w in P.items() if i in R and j in R}
    boundary_slots=[R[i] for i in boundary]+list(range(len(rest),new_n))
    for mask,value in enumerate(table):
        if not value:continue
        spread=[x for j,x in enumerate(boundary_slots) if mask>>j&1];value=int(value)
        if not spread:C+=value
        elif len(spread)==1:lin[spread[0]]+=value
        elif len(spread)==2:
            ij=tuple(sorted(spread));pairs[ij]=pairs.get(ij,0)+value
        else:return dict(status='inherited_fiber_minimum_nonquadratic',boundary=boundary,
                         first_mobius_support=spread,first_mobius_coefficient=value)
    return dict(status='exact_quadratic_fiber_minimum',boundary=boundary,
                coefficients=_zero_auxiliary_vector(C,lin,pairs))
