"""Exact local checks for the private-core ternary carry-layer obstruction.

See round2817/TERNARY_CARRY_LAYER_OBSTRUCTION.md for the proof using
small sumsets, affine state-energy differences, and forced zero rows.
"""

from itertools import combinations, product

from compiler.ternary_shifted_series import _program, normal_form, signed_trit_product_states


MINOR_ROWS = (0,1,2,3,4,5,6)
TRADE = (1,-1,0,0,1,-1,-1,0,1)


def local_states():
    """Fixed sign +1, all nine raw trit pairs with the existing core outputs."""
    out = []
    for (b,c),(d,e) in product(((1,0),(0,0),(0,1)), repeat=2):
        h,k,carry = signed_trit_product_states((1,b,c,1-d,e))
        if carry != int(not c or e):
            raise ValueError('local carry label changed')
        out.append(((b,c,d,e,h,k),carry))
    return tuple(out)


def verify_local_affine_obstruction():
    """All real-affine integer labels have integral coefficients on this domain.

    The integer affine trade annihilates all such labels but not the carry;
    it also rules out affine nonzero multiples of the carry modulo any
    modulus on which that multiple is nonzero.
    """
    from sympy import Matrix

    words = local_states()
    rows = [[1,*raw] for raw,_ in words]
    determinant = int(Matrix([rows[i] for i in MINOR_ROWS]).det())
    if abs(determinant)!=1:
        raise ValueError('local basis no longer has a unimodular witness')
    if any(sum(a*r[j] for a,r in zip(TRADE,rows,strict=True)) for j in range(7)):
        raise ValueError('local affine trade does not annihilate all columns')
    valuation = sum(a*c for a,(_,c) in zip(TRADE,words,strict=True))
    if valuation!=1:
        raise ValueError('local affine trade lost the carry')
    return dict(physical_features=6,local_rows=words,unimodular_rows=MINOR_ROWS,
                determinant=determinant,affine_trade=TRADE,carry_trade=valuation)


def scan_private_carry_windows(exponents=range(5,12)):
    """Find actual disjoint triples to which the theorem applies.

    Each carried pair uses only its two original state bits; sites already
    carrying an independent orientation output are not counted. The proof
    only needs one residue decoder to have the common order-three weights.
    """
    from compiler.ternary_midpoint_extension import pair_keys

    local = verify_local_affine_obstruction()
    runs=[]
    for exponent in exponents:
        leaf,_,_,records,_ = _program(exponent,3)
        m=leaf['modulus']
        menus={}
        pure={}
        for side,weights in zip(('left','right'), normal_form(exponent,3),strict=True):
            opts=[]
            for (i,j),(h,k,carry,orientation) in records.items():
                if carry is None or orientation is not None:
                    continue
                weight=leaf[side+'_weights'][carry]
                if weight and 3*weight%m==0:
                    opts.append((i,j,carry,weight))
            menus[side] = [subset for subset in combinations(opts,3)
                           if len({i for row in subset for i in row[:2]})==6]
            pure[side] = []
            p=3**(exponent-2)
            for window in menus[side]:
                poly = [[weights.get(k,0) for k in pair_keys(exponent,i,j)] for i,j,_,_ in window]
                if all(a%p==0 and a//p%3 and not any((b,c,d)) for a,b,c,d in poly):
                    pure[side].append(dict(window=window,pair_polynomials=poly,valuation=exponent-2))
        runs.append(dict(exponent=exponent,modulus=m,leaf_width=leaf['variables'],
                         windows=menus,pure_products=pure))
    return dict(status='proved_private_three_carry_no_two_bit_packet',local=local,runs=runs,
                scope='quadratic with two fresh state bits, independent private fixed parent cores; affine readout over the original ternary prime-power modulus')
