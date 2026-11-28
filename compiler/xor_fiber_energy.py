"""Exact quadratic elimination along a Boolean XOR fiber.

Straight coordinate minimization drops one literal. Here both preimages are
allowed to differ in several literals, and the output coordinates record
their XOR relative to a pivot. Arithmetic is a separate proof obligation.
"""
from itertools import combinations

import numpy as np

from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def project_words(words,direction,n,*,pivot=None):
    """Map both words in each direction orbit to the pivot-zero section."""
    pivot=direction.bit_length()-1 if pivot is None else pivot
    if not (0<=pivot<n and direction>>pivot&1):raise ValueError('pivot must be in XOR direction')
    z=np.asarray(words,dtype=np.int64)
    z=z^(((z>>pivot)&1)*direction)
    # The deterministic section deletes the pivot-zero coordinate.
    return (z&((1<<pivot)-1))|((z>>(pivot+1))<<pivot)


def minimum(coefficients,n,direction,*,max_boundary=12,pivot=None):
    """Replay both branches locally and return Q iff the exact minimum is quadratic."""
    if (type(n) is not int or not 2<=n<=64 or type(direction) is not int
            or not 0<direction<1<<n or not 1<=direction.bit_count()<=6
            or not 1<=max_boundary<=15 or sum(map(abs,coefficients))>=1<<47):
        raise ValueError('bounded exact XOR-fiber energy probe required')
    c,L,P=_zero_auxiliary_terms(coefficients,n)
    pivot=direction.bit_length()-1 if pivot is None else pivot
    if not (0<=pivot<n and direction>>pivot&1):raise ValueError('pivot must be in XOR direction')
    flip={i for i in range(n) if direction>>i&1}
    edges={ij:int(v) for ij,v in P.items() if v and flip.intersection(ij)}
    neighbors={i for ij in edges for i in ij}
    boundary=sorted((flip|neighbors)-{pivot});k=len(boundary)
    keep=[i for i in range(n) if i!=pivot]
    report=dict(direction=direction,pivot=pivot,boundary=boundary,coefficients=None,retained_axes=keep)
    if k>max_boundary:return dict(report,status='boundary_exceeds_budget')
    index={j:i for i,j in enumerate(boundary)}
    words=np.arange(1<<k,dtype=np.int64)
    B={j:(words>>i)&1 for j,i in index.items()}
    B[pivot]=np.zeros(len(words),dtype=np.int64)
    def branch(bit):
        X={i:b^(bit if i in flip else 0) for i,b in B.items()}
        result=np.zeros(len(words),dtype=np.int64)
        for i in flip:result+=int(L[i])*X[i]
        for (i,j),v in edges.items():result+=v*X[i]*X[j]
        return result
    values=np.minimum(branch(0),branch(1));t=values.copy()
    for bit in range(k):
        high=(words>>bit)&1==1;t[high]-=t[words[high]^(1<<bit)]
    high=[int(w) for w in np.flatnonzero(t) if int(w).bit_count()>2]
    if high:
        return dict(report,status='exact_minimum_nonquadratic',higher_terms=len(high),
                    max_degree=max(w.bit_count() for w in high),
                    first_obstruction=(high[0],int(t[high[0]])))
    positions={i:j for j,i in enumerate(keep)}
    linear=[0 if i in flip else int(L[i]) for i in keep]
    pairs={(positions[i],positions[j]):int(v) for (i,j),v in P.items() if v and not flip.intersection((i,j))}
    for w in map(int,np.flatnonzero(t)):
        if not w:continue
        at=[positions[i] for j,i in enumerate(boundary) if w>>j&1]
        if len(at)==1:linear[at[0]]+=int(t[w])
        else:pairs[tuple(at)]=pairs.get(tuple(at),0)+int(t[w])
    return dict(report,status='exact_quadratic_xor_fiber_minimum',
                coefficients=list(map(int,_zero_auxiliary_vector(int(c)+int(t[0]),linear,pairs))),
                exact_minimum_table=values.tolist())


def conditional_separator(coefficients,n,proof,source_zeros,*,seconds=1.5):
    """Replace the exact minimum by a quadratic with the same projected zero set.

    Do not require equality of energies away from zeros. Conditional minima
    of the unaffected part of Q give the exact RHS for a new boundary QUBO.
    HiGHS only proposes a primal or dual; integer replay is required.
    """
    from fractions import Fraction
    from math import gcd,lcm
    import warnings
    from scipy.optimize import OptimizeWarning,linprog

    if not 2<=n<=19 or len(proof['boundary'])>13 or not source_zeros:
        raise ValueError('bounded conditional XOR-fiber full scan required')
    c,L,P=_zero_auxiliary_terms(coefficients,n)
    keep=proof['retained_axes'];direction=proof['direction'];pivot=proof['pivot']
    affected={i for i in range(n) if direction>>i&1}
    positions={i:j for j,i in enumerate(keep)}
    axes=[positions[j] for j in proof['boundary']];k=len(axes)
    base_linear=[0 if i in affected else int(L[i]) for i in keep]
    base_pairs={(positions[i],positions[j]):int(v) for (i,j),v in P.items()
                if v and not affected.intersection((i,j))}
    def pattern(words):
        return sum((((words>>j)&1)<<i for i,j in enumerate(axes)),np.zeros(len(words),dtype=np.int64))
    h=np.full(1<<k,1<<55,dtype=np.int64)
    for lo in range(0,1<<(n-1),8192):
        w=np.arange(lo,min(lo+8192,1<<(n-1)),dtype=np.int64)
        values=np.full(len(w),c,dtype=np.int64)
        for j,a in enumerate(base_linear):
            if a:values+=a*((w>>j)&1)
        for (i,j),a in base_pairs.items():values+=a*((w>>i)&1)*((w>>j)&1)
        np.minimum.at(h,pattern(w),values)
    care=np.zeros(1<<k,dtype=bool);care[pattern(project_words(source_zeros,direction,n,pivot=pivot))]=True
    if np.all(care) and proof['status']=='exact_minimum_nonquadratic':
        return dict(status='full_boundary_care_forces_nonquadratic',coefficients=None,care=int(care.sum()))
    monomials=[0,*[1<<j for j in range(k)],*[(1<<i)|(1<<j) for i,j in combinations(range(k),2)]]
    F=(np.arange(1<<k)[:,None]&monomials)==monomials
    def lp(*args,**kwargs):
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='Unrecognized options detected.*threads',category=OptimizeWarning)
            return linprog(*args,**kwargs,method='highs',options=dict(threads=1,time_limit=seconds))
    lower=(~care).astype(np.int64)-h
    res=lp(np.zeros(len(monomials)),A_eq=F[care],b_eq=lower[care],A_ub=-F[~care].astype(int),
           b_ub=-lower[~care],bounds=(None,None))
    unresolved=dict(status='conditional_separator_unresolved',coefficients=None,numerical_status=int(res.status),
                    care=int(care.sum()))
    if res.x is None:
        if res.status!=2:return unresolved
        # A free multiplier on each zero equation, a nonnegative multiplier
        # on the other rows. A strictly positive lower-bound combination
        # whose quadratic moments all vanish proves scoped infeasibility.
        from compiler.local_quadratic_separator import _integer_proposals
        dual=lp(np.zeros(len(F)),A_eq=np.vstack((F.T,lower)),b_eq=[*([0]*len(monomials)),1],
                bounds=[(None,None) if x else (0,None) for x in care])
        if dual.x is not None:
            for values in _integer_proposals(dual.x):
                rows=[i for i,v in enumerate(values) if v]
                y=np.asarray([values[i] for i in rows],dtype=object)
                if any(values[i]<0 and not care[i] for i in rows) or np.any(y@F[rows]):continue
                gap=sum(values[i]*int(lower[i]) for i in rows)
                if gap>0:
                    return dict(unresolved,status='exact_conditional_separator_infeasible_fixed_outside_terms',
                                dual={str(i):values[i] for i in rows},contradiction_lower_bound=gap)
        return unresolved
    for limit in (128,4096,65536):
        r=[Fraction(float(v)).limit_denominator(limit) for v in res.x];scale=lcm(*(x.denominator for x in r))
        q=[x.numerator*(scale//x.denominator) for x in r]
        if sum(map(abs,q))+scale*(abs(c)+sum(map(abs,base_linear))+sum(map(abs,base_pairs.values())))>=1<<49:
            continue
        conditional=scale*h+F@np.asarray(q,dtype=np.int64)
        if np.any(conditional[care]) or np.any(conditional[~care]<1):continue
        new_L=[scale*v for v in base_linear];new_P={ij:scale*v for ij,v in base_pairs.items()}
        for i,v in enumerate(q[1:1+k]):new_L[axes[i]]+=v
        for (i,j),v in zip(combinations(axes,2),q[1+k:]):new_P[i,j]=new_P.get((i,j),0)+v
        values=_zero_auxiliary_vector(scale*c+q[0],new_L,new_P);g=gcd(*values) or 1
        return dict(proof,status='exact_signed_conditional_separator',coefficients=[int(v//g) for v in values],
                    original_energy_preservation_required=False,unaffected_scale=scale,care=int(care.sum()),
                    complete_boundary_rows=1<<k,conditional_replay_all_rows=True)
    return unresolved


def order_two_directions(left,right,modulus,*,support=4):
    """Enumerate small whole-cube simultaneous flips preserving both decoders."""
    if len(left)!=len(right):raise ValueError('unaligned decoders')
    columns=list(zip(left,right));eligible=[i for i,(a,b) in enumerate(columns)
                                        if not ((2*a)%modulus or (2*b)%modulus)]
    for k in range(1,min(support,len(eligible))+1):
        for axes in combinations(eligible,k):
            if all(sum(columns[i][s] for i in axes)%modulus==0 for s in range(2)):
                yield sum(1<<i for i in axes)


def free_high_phase_directions(leaf,*,support=4):
    """Find extra kernel directions after one coverage-preserving high-bit phase.

    An energy-free column (H,H) enumerates a complete top-bit orbit. Toggling
    both readouts by H times any OTHER coordinate just permutes each orbit.
    This can make a formerly nonzero diagonal XOR-direction sum vanish.
    """
    m=leaf['modulus'];H=m//2;n=leaf['variables']
    if m<4 or m&(m-1):raise ValueError('dyadic high-orbit phase required')
    _,linear,pairs=_zero_auxiliary_terms(leaf['coefficients'],n)
    active={i for (j,k),v in pairs.items() if v for i in (j,k)}
    cols=list(zip(leaf['left_weights'],leaf['right_weights']))
    free=next((i for i,(a,b) in enumerate(cols) if (a,b)==(H,H) and i not in active and not linear[i]),None)
    if free is None:return
    eligible=[i for i,(a,b) in enumerate(cols) if not (2*a%m or 2*b%m)]
    for k in range(2,min(support,len(eligible))+1):
        for axes in combinations(eligible,k):
            if tuple(sum(cols[i][s] for i in axes)%m for s in range(2))!=(H,H):continue
            for phase in axes:
                if phase==free or cols[phase]==(H,H):continue
                changed=dict(leaf,left_weights=list(leaf['left_weights']),right_weights=list(leaf['right_weights']))
                for side in ('left','right'):changed[side+'_weights'][phase]=(changed[side+'_weights'][phase]+H)%m
                yield sum(1<<i for i in axes),phase,free,changed
