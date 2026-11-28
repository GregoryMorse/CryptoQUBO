"""Exact necessary envelopes for a characteristic class and one paired class.

Let U be an even difference space and C=c+U the odd characteristic class.
All Q(C) span a quadratic-in-dim(U) linear envelope H. Paired states in
one further class r+U contribute Q(s)+cross(r,s) modulo H, where s is the
XOR of their differences. An even r forces s=0 by complement norm.
Thus enumerate s in U, solve LINEAR equations for odd r, not all 2**width r.
No integer0..3 labelability or output-count bound is asserted here.
"""
from itertools import combinations
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique,linear_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(quadratic,width,old,wanted,basis,characteristic):
    basis=tuple(basis)
    if (type(width) is not int or not 1 <= width <= 48 or not 1 <= len(basis) <= 13
            or len(BinarySpan(basis).basis)!=len(basis)
            or any(type(u) is not int or not 0 < u < 1 << width or u.bit_count()%2 for u in basis)
            or type(characteristic) is not int or not 0 <= characteristic < 1 << width
            or characteristic.bit_count()%2!=1 or len(old)>128
            or type(wanted) is not int or wanted<0 or any(type(v) is not int or v<0 for v in old)):
        raise ValueError('bounded independent even space and odd characteristic required')
    rows=pair_rows(quadratic,width)
    qc=clique(rows,characteristic)
    cross=[cross_columns(rows,u) for u in basis]
    columns=[*old,qc,*[clique(rows,characteristic^u)^qc for u in basis]]
    for i,j in combinations(range(len(basis)),2):
        v=0
        for axis in range(width):
            if basis[j] >> axis & 1:v^=cross[i][axis]
        columns.append(v)
    H=BinarySpan(tuple(columns))
    return dict(width=width,rows=rows,basis=basis,characteristic=characteristic,
        wanted=wanted,columns=columns,H=H,cross=cross,
        envelope_rank=len(H.basis),target_in_single_characteristic_envelope=not H.reduce(wanted)[0])


def all_differences(prepared):
    values=[0]
    for u in prepared['basis']:values.extend(v^u for v in tuple(values))
    return values


def one_wing_class(prepared,difference):
    return wing_classes(prepared,[difference])


def wing_classes(prepared,differences):
    """Exact projected linear necessary condition for <=4 odd wing classes."""
    n=prepared['width']
    differences=tuple(differences);k=len(differences)
    U=BinarySpan(prepared['basis'])
    if (not 1 <= k <= 4 or any(type(u) is not int or not 0 < u < 1 << n
            or U.reduce(u)[0] for u in differences)):
        raise ValueError('nonzero literal U difference required')
    H=prepared['H'];rows=prepared['rows']
    # Quotient out H before Gaussian elimination; parity(r)=1 is literal.
    columns=[(H.reduce(v)[0] << k)^(1 << j) for j,u in enumerate(differences)
             for v in cross_columns(rows,u)]
    target=prepared['wanted']
    for u in differences:target^=clique(rows,u)
    target=(H.reduce(target)[0] << k)^((1 << k)-1)
    family=linear_family(columns,target)
    if family is None:
        space=BinarySpan(tuple(columns));rem,_=space.reduce(target)
        dual=1 << (rem.bit_length()-1)
        for p in sorted(space.basis):
            if (dual&space.basis[p][0]).bit_count()%2:dual^=1 << p
        if any((dual&v).bit_count()%2 for v in columns) or (dual&target).bit_count()%2!=1:
            raise ValueError('one-wing exact dual failed original quotient columns')
        return dict(feasible=False,dual=dual)
    word,kernel=family
    cross_value=0
    anchors=[word >> (j*n)&((1 << n)-1) for j in range(k)]
    original=prepared['wanted']
    for r,u in zip(anchors,differences):
        original^=clique(rows,u)
        for i,v in enumerate(cross_columns(rows,u)):
            if r >> i & 1:cross_value^=v
    rem,_=H.reduce(original^cross_value)
    if rem or any(r.bit_count()%2!=1 for r in anchors):
        raise ValueError('one-wing witness failed original arithmetic geometry')
    return dict(feasible=True,anchor_class_representative=anchors[0] if k==1 else None,
        anchor_class_representatives=anchors,anchor_nullity=len(kernel),
        integer_range_AND_output_cost_NOT_established=True)
