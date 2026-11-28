"""Exact pinned-section reflection for a unit inverse leaf over an odd prime.

Reflection (U,V) -> (c*V,c^-1*U) permutes the inverse graph. A pinned
section need only meet every orbit, not contain a prechosen half of the
residues. Columns fixed by the reflection are not duplicated or gated.
"""

from math import isqrt

from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def prime_required(p):
    if p<3 or p%2==0 or any(p%d==0 for d in range(3,isqrt(p)+1,2)):
        raise ValueError('odd prime modulus required')


def maximal_masks(words, groups, variables, *, limit=4096):
    """All maximal constant-pinning patterns that meet every semantic group.

    Every surviving section contains an anchor word from one group. For a
    fixed anchor each alternative supplies a down-set of compatible literal
    masks. Intersect those down-sets by retaining only their maximal generators.
    """
    if not groups or any(not words_in_group for words_in_group in groups):
        raise ValueError('complete nonempty witness groups required')
    if any(w<0 or w>=1<<variables for w in words):raise ValueError('unbounded witness')
    all_bits=(1<<variables)-1
    order=sorted(groups,key=len);patterns=set()
    for anchor in order[0]:
        maximal={all_bits}
        for group in order[1:]:
            equal={all_bits^(w^anchor) for w in group}
            if len(equal)*len(maximal)>4*limit:raise OverflowError('bounded pin-mask frontier exceeded')
            joined={a&b for a in maximal for b in equal};bank=[]
            for w in sorted(joined,key=lambda v:(-v.bit_count(),v)):
                if not any(w & v == w for v in bank):bank.append(w)
            if len(bank)>limit:raise OverflowError('bounded pin-mask frontier exceeded')
            maximal=set(bank)
        patterns.update((mask,anchor&mask) for mask in maximal)
    return tuple(sorted(patterns,key=lambda v:(-v[0].bit_count(),v)))


def reflection_geometry(leaf, zeros, c):
    p=leaf['modulus'];n=leaf['variables'];prime_required(p)
    if leaf['target']!=1 or type(c)is not int or not 1<=c<p:
        raise ValueError('unit leaf and normalized reflection parameter required')
    by_orbit={}
    for word in zeros:
        a,b=((leaf[s+'_offset']+sum(w*(word>>i&1) for i,w in enumerate(leaf[s+'_weights'])))%p
             for s in ('left','right'))
        if a*b%p!=1:raise ValueError('not an exact inverse zero chart')
        by_orbit.setdefault(min(a,c*b%p),[]).append(word)
    required={min(a,c*pow(a,-1,p)%p) for a in range(1,p)}
    if set(by_orbit)!=required:raise ValueError('incomplete reflection orbit coverage')
    changed=sum(1<<i for i,(a,b) in enumerate(zip(leaf['left_weights'],leaf['right_weights'])) if (a-c*b)%p)
    return by_orbit,changed


def compile_reflection_section(leaf,zeros,c,mask,bits):
    """Construct a globally nonnegative quadratic from a proved parent chart."""
    p=leaf['modulus'];n=leaf['variables'];inv=pow(c,-1,p)
    if not 0<=bits<=mask<1<<n or bits&mask!=bits:raise ValueError('invalid constant pins')
    groups,_=reflection_geometry(leaf,zeros,c)
    if not all(any(word&mask==bits for word in group) for group in groups.values()):
        raise ValueError('constant section misses a required inverse orbit')
    keep=[i for i in range(n) if not (mask>>i&1)];d=len(keep);slot={i:j for j,i in enumerate(keep)}
    # Gauge the origin to a surviving nonfixed zero where possible. This
    # guarantees that a necessary selector has a visible decoder column.
    section=[word for word in zeros if word&mask==bits]
    left=lambda word:(leaf['left_offset']+sum(w*(word>>i&1) for i,w in enumerate(leaf['left_weights'])))%p
    active_origin=next((word for word in section if left(word)**2%p!=c),None)
    origin=section[0] if active_origin is None else active_origin
    shift=[origin>>i&1 for i in range(n)]
    aliases=[(slot.get(i),shift[i],1-2*shift[i] if i in slot else 0) for i in range(n)]
    C,L,Q=_zero_auxiliary_terms(restrict_coefficients(leaf['coefficients'],aliases,d),d)
    l0,r0=((leaf[s+'_offset']+sum(w*b for w,b in zip(leaf[s+'_weights'],shift)))%p for s in ('left','right'))
    a=[(1-2*shift[i])*leaf['left_weights'][i]%p for i in keep]
    b=[(1-2*shift[i])*leaf['right_weights'][i]%p for i in keep]
    from_a=[(c*y-x)%p for x,y in zip(a,b)];from_b=[(inv*x-y)%p for x,y in zip(a,b)]
    switch=[i for i,v in enumerate(from_a) if v]
    isolated=active_origin is None
    if not isolated:
        a.append((c*r0-l0)%p);b.append((inv*l0-r0)%p);L.append(0)
        for i in switch:
            z=len(L);L.append(3);a.append(from_a[i]);b.append(from_b[i])
            Q[i,d]=1;Q[i,z]=-2;Q[d,z]=-2
    if any(not x and not y for x,y in zip(a,b)):
        raise ValueError('unit reflection would introduce a hidden port')
    d=len(L)
    return dict(modulus=p,target=1,variables=d,auxiliary_bits=0,
                left_offset=l0,right_offset=r0,left_weights=a,right_weights=b,
                coefficients=_zero_auxiliary_vector(C,L,Q),
                interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
                construction_type='prime_inverse_orbit_reflection_section',
                reflection=dict(parameter=c,pin_mask=mask,pin_bits=bits,origin=origin,gated_columns=switch),
                uniform_linear_unit_inverse_compiler_proved=False)
