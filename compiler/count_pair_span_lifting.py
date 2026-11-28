"""Pay a relaxed wing factor's missing cost by changing its pair basis.

For independent even differences u_j spanning W, complement norm forces all
anchors odd. Modulo cross(E_even,W), their signature depends only on
s=XOR(u_j): Q(s)+cross(e0,s). Every nonzero s in W is the sum of a basis.
Thus at most15 linear checks exhaust ALL bases of a four-direction span.
This is exact coefficient geometry, not integer0..3 labelability.
"""
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique,linear_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def basis_with_sum(basis,code):
    basis=tuple(basis);k=len(basis)
    if (not 1 <= k <= 4 or len(BinarySpan(basis).basis)!=k
            or type(code) is not int or not 0 < code < 1 << k):
        raise ValueError('independent at-most-four basis and nonzero sum code required')
    total=0;wanted=0
    for i,u in enumerate(basis):
        total^=u
        if code >> i & 1:wanted^=u
    j=(code&-code).bit_length()-1
    changed=list(basis);changed[j]^=total^wanted
    result=0
    for u in changed:result^=u
    if result!=wanted or len(BinarySpan(changed).basis)!=k:
        raise ValueError('sum-preserving invertible basis change failed')
    return changed


def prepare(quadratic,width,wanted,basis):
    basis=tuple(basis)
    if (type(width) is not int or not 2 <= width <= 48 or not 1 <= len(basis) <= 4
            or len(BinarySpan(basis).basis)!=len(basis)
            or any(type(u) is not int or not 0 < u < 1 << width or u.bit_count()%2 for u in basis)
            or type(wanted) is not int or wanted<0):
        raise ValueError('bounded independent even pair-difference span required')
    rows=pair_rows(quadratic,width);columns=[]
    for u in basis:
        cross=cross_columns(rows,u)
        columns.extend(cross[0]^cross[i] for i in range(1,width))
    return dict(width=width,rows=rows,wanted=wanted,basis=basis,columns=columns,
        space=BinarySpan(tuple(columns)))


def scout(prepared):
    n=prepared['width'];rows=prepared['rows'];W=prepared['basis'];space=prepared['space']
    cases=[]
    for code in range(1,1 << len(W)):
        s=0
        for i,u in enumerate(W):
            if code >> i & 1:s^=u
        target=prepared['wanted']^clique(rows,s)^cross_columns(rows,s)[0]
        rem,_=space.reduce(target)
        case=dict(sum_code=code,aggregate_difference=s,linear_feasible=not rem)
        if rem:
            dual=1 << (rem.bit_length()-1)
            for p in sorted(space.basis):
                if (dual&space.basis[p][0]).bit_count()%2:dual^=1 << p
            if any((dual&v).bit_count()%2 for v in prepared['columns']) or (dual&target).bit_count()%2!=1:
                raise ValueError('pair-span rejection dual failed literal geometry replay')
            case['dual']=dual
        else:
            basis=basis_with_sum(W,code);columns=[];target=prepared['wanted']
            for u in basis:
                cross=cross_columns(rows,u)
                columns.extend(cross[0]^cross[i] for i in range(1,n))
                target^=clique(rows,u)^cross[0]
            family=linear_family(columns,target)
            if family is None:raise ValueError('sum test did not lift to its actual pair basis')
            word,kernel=family;masks=[];value=0
            for j,u in enumerate(basis):
                r=1
                for i in range(1,n):
                    if word >> (j*(n-1)+i-1)&1:r^=1^(1 << i)
                masks.extend((r,r^u));value^=clique(rows,r)^clique(rows,r^u)
            if value!=prepared['wanted'] or any(m.bit_count()%2!=1 for m in masks):
                raise ValueError('lifted pair-span witness failed original odd-mask/carry replay')
            case.update(differences=basis,odd_count_masks=masks,anchor_even_word=word,
                full_anchor_nullity=len(kernel),all_anchor_null_directions_STILL_available=True,
                integer_range_NOT_established=True)
        cases.append(case)
    return dict(status='complete_independent_pair_basis_sum_census',cases=cases,
        tested_nonzero_sums=len(cases),feasible_sums=sum(c['linear_feasible'] for c in cases),
        scope='ALLbasesofTHISindependentW,oddanchors,nooldcountoutputs. '
              'All-oddnecessityrequiresseparatefull-carecomplementpreflight. NotallQUBOs/radices.')
