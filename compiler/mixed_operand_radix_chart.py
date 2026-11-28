"""Construct finite inverse charts after an invertible TWO-operand mixing.

x=offset_x+g_x*u+h_x*v, y=offset_y+g_y*u+h_y*v (mod m).
This changes the coordinate family, not the inverse relation. It constructs
complete arithmetic representatives, not a quadratic energy or circuit.
"""
from math import gcd


def bounded_radix(modulus):
    if type(modulus)is not int or not 3<=modulus<=127:raise ValueError('explicit small modular radix required')
    k=(modulus-1).bit_length()
    return sorted([*(1<<i for i in range(k-1)),modulus-(1<<(k-1))])


def construct(modulus,g,h,offset=(0,0),radices=None,extra_column=None):
    default=bounded_radix(modulus);g=tuple(g);h=tuple(h);offset=tuple(offset)
    if (len(g)!=2 or len(h)!=2 or len(offset)!=2
            or any(type(v)is not int for v in(*g,*h,*offset))):
        raise ValueError('literal two-operand affine basis required')
    g=tuple(v%modulus for v in g);h=tuple(v%modulus for v in h);offset=tuple(v%modulus for v in offset)
    det=(g[0]*h[1]-g[1]*h[0])%modulus
    if gcd(det,modulus)!=1:raise ValueError('mixing determinant must be a modular unit')
    radices=[default,default]if radices is None else radices
    if len(radices)!=2:raise ValueError('one radix for each mixed coordinate required')
    lookup=[]
    for radix in radices:
        if (not 1<=len(radix)<=8 or any(type(w)is not int or not 0<w<modulus for w in radix)):
            raise ValueError('bounded positive mixed-coordinate radix required')
        codes={}
        for word in range(1<<len(radix)):
            value=sum(v*(word>>i&1)for i,v in enumerate(radix))%modulus
            codes.setdefault(value,word)
        if set(codes)!=set(range(modulus)):raise ValueError('mixed radix does not cover every residue')
        lookup.append(codes)
    if extra_column is not None:
        if len(extra_column)!=2 or any(type(v)is not int for v in extra_column):
            raise ValueError('literal shared extra decoder column required')
        extra_column=tuple(v%modulus for v in extra_column)
        if extra_column==(0,0):raise ValueError('an extra decoder bit cannot be a hidden auxiliary')
    core=sum(map(len,radices));n=core+int(extra_column is not None)
    if n>17:raise ValueError('explicit small final chart profile required')
    inverse=pow(det,-1,modulus);care=[]
    for a in range(modulus):
        if gcd(a,modulus)!=1:continue
        b=pow(a,-1,modulus)
        for digit in range(2 if extra_column is not None else 1):
            dx=(a-offset[0]-(extra_column[0]*digit if extra_column else 0))%modulus
            dy=(b-offset[1]-(extra_column[1]*digit if extra_column else 0))%modulus
            u=(h[1]*dx-h[0]*dy)*inverse%modulus
            v=(-g[1]*dx+g[0]*dy)*inverse%modulus
            word=lookup[0][u]|(lookup[1][v]<<len(radices[0]))|(digit<<core);care.append(word)
    L=[g[0]*w%modulus for w in radices[0]]+[h[0]*w%modulus for w in radices[1]]
    R=[g[1]*w%modulus for w in radices[0]]+[h[1]*w%modulus for w in radices[1]]
    if extra_column is not None:L.append(extra_column[0]);R.append(extra_column[1])
    pairs=set()
    for word in care:
        a=(offset[0]+sum(w*(word>>i&1)for i,w in enumerate(L)))%modulus
        b=(offset[1]+sum(w*(word>>i&1)for i,w in enumerate(R)))%modulus
        if a*b%modulus!=1:raise ValueError('mixed arithmetic chart produced a false inverse')
        pairs.add((a,b))
    expected={(a,pow(a,-1,modulus))for a in range(modulus)if gcd(a,modulus)==1}
    if pairs!=expected:raise ValueError('mixed arithmetic chart lost a unit inverse pair')
    return dict(modulus=modulus,proposed_variables=n,left_offset=offset[0],right_offset=offset[1],
        left_weights=L,right_weights=R,mapped_source_zero_words=sorted(care),
        mixing_generators=[list(g),list(h)],mixing_determinant=det,mixing_offset=list(offset),
        extra_shared_decoder_column=list(extra_column)if extra_column is not None else None,
        mixed_coordinate_radices=[list(r)for r in radices],separator_constructed=False,quadraticity_NOT_assumed=True,
        construction_type='invertible_two_operand_mixing_then_complete_radix_coordinates')
