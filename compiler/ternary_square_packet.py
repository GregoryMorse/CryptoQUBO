"""Share one balanced residue and carry across a signed mod-three square."""

from itertools import combinations

from sat_qubo.modular_cache import _zero_auxiliary_vector


def balanced_carry_weights(radius):
    """Exact interval [-radius,radius] with a minimal number of bits."""
    if type(radius) is not int or not 0<=radius<=32:
        raise ValueError('bounded carry radius required')
    bound=2*radius
    if not bound:
        return ()
    bits=bound.bit_length()
    prefix=tuple(1<<i for i in range(bits-1))
    return (*prefix,bound-sum(prefix))


def signed_square_packet(width,sign,source_offset,source_weights,bound):
    """Compile s*(S mod 3)^2 for an affine S in [-bound,bound].

    Caller supplies the source promise. On its satisfying rows, adding
    these atoms adds no energy exactly at the lifted balanced residue.
    The last two fields are the signed-square readout and the affine
    zero equality, both in the final physical coordinates.
    """
    if not 0<=sign<width or type(bound) is not int or not 0<=bound<=32:
        raise ValueError('bounded signed-square source required')
    if (any(type(i) is not int or not 0<=i<width or type(v) is not int for i,v in source_weights.items())
            or type(source_offset) is not int or 2*source_offset+sum(source_weights.values())):
        raise ValueError('the input affine form must negate under bit complement')
    radius=(bound+1)//3
    carry=balanced_carry_weights(radius)
    b,c=width,width+1
    eq={i:v for i,v in source_weights.items() if v}
    eq.update({b:1,c:-1,**{c+1+i:-3*t for i,t in enumerate(carry)}})
    eq_offset=source_offset+3*radius
    axes=tuple(sorted(eq))
    weights=tuple(eq[i] for i in axes)
    square=tuple(_zero_auxiliary_vector(eq_offset**2,[v*v+2*v*eq_offset for v in weights],
                                      {(i,j):2*weights[i]*weights[j] for i,j in combinations(range(len(weights)),2)}))
    nae=tuple(_zero_auxiliary_vector(1,[-1]*3,{(0,1):1,(0,2):1,(1,2):1}))
    return dict(variables=c+1+len(carry),added=2+len(carry),bits=(b,c),carry_weights=carry,
                atoms=((square,tuple((i,0,1) for i in axes)),(nae,((sign,0,1),(b,0,1),(c,0,1)))),
                readout=(-2,{sign:2,b:1,c:1}),null_form=(eq_offset,eq))


def check_midpoint_pairs(n,A,D):
    """Check the invariant leading pair coefficients by two-trit restrictions."""
    from compiler.ternary_midpoint_extension import pair_keys
    from compiler.ternary_shifted_series import key
    m=3**n
    if any(k[0] for k in D) or any(sum(k[1:])%2!=1 for k in D):
        raise ValueError('the difference must be sign-independent and odd')
    records=[]
    for i,j in combinations(range(1,n),2):
        P,_,S,R=pair_keys(n,i,j)
        u=(D.get(key(n,(i,1)),0)+D.get(R,0))%m
        v=(D.get(key(n,(j,1)),0)+D.get(S,0))%m
        if u%3**(i+1)!=3**i or v%3**(j+1)!=3**j:
            raise ValueError('pair-restricted difference lost triangular leading values')
        def at(y):
            return sum(v*y**k[j] for k,v in A.items()
                       if not any(a for t,a in enumerate(k) if t not in (0,i,j)))%m
        plus,minus=at(1),at(-1)
        if (plus%3!=1 or minus%3!=1 or (plus*plus-1-(u+v)**2)%m
                or (minus*minus-1-(u-v)**2)%m):
            raise ValueError('two-trit midpoint roots failed the exact square identity')
        p=(plus-minus)*pow(2,-1,m)%m
        if p!=A.get(P,0) or (p*(plus+minus)-2*u*v)%m:
            raise ValueError('signed-pair divided difference did not replay')
        expected=3**(i+j) if i+j<n else 0
        if (expected and p%(3*expected)!=expected) or (not expected and p):
            raise ValueError('an exact leading pair valuation was lost')
        records.append((i,j,p))
    if sum(bool(c) for i,j,c in records)!=(n-2)**2//4:
        raise ValueError('triangular pair count failed')
    return records
