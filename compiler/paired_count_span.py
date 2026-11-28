"""Exact linear geometry for pairs of unknown count coefficient masks.

For fixed u, Q(a)+Q(a+u)=Q(u)+cross(a,u). Therefore fixing two
pair differences turns FOUR unknown cliques into a linear GF2 system.
This does not prove their integer0..3 labelability, selector cardinality,
or that a small chosen difference bank is exhaustive.
"""
from compiler.two_count_clique_linearization import pair_rows, cross_columns, clique, linear_family
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare(quadratic, width, old, wanted, differences):
    differences = tuple(differences)
    if (type(width) is not int or not 1 <= width <= 48 or not 1 <= len(differences) <= 4
            or any(type(u) is not int or not 0 < u < 1 << width or u.bit_count()%2 for u in differences)
            or len(old) > 128 or any(type(v) is not int or v < 0 for v in old)
            or type(wanted) is not int or wanted < 0):
        raise ValueError('bounded fixed EVEN pair differences and exact count geometry required')
    rows = pair_rows(quadratic,width)
    columns = [col for u in differences for col in cross_columns(rows,u)]+list(old)
    target = wanted
    for u in differences:
        target ^= clique(rows,u)
    result = linear_family(columns,target)
    if result is None:
        return None
    particular,kernel = result
    return dict(particular=particular,kernel=list(kernel),width=width,differences=list(differences),
        old_selectors=len(old),linear_unknowns=len(columns),linear_rank=len(columns)-len(kernel),
        range_labelability_NOT_established=True,selector_cardinality_NOT_enforced=True,
        exact_full_linear_solution_family=True)


def masks_and_selectors(family, word):
    width = family['width']
    if type(word) is not int or not 0 <= word < 1 << family['linear_unknowns']:
        raise ValueError('bounded literal linear-family coefficient word required')
    masks = []
    for j,u in enumerate(family['differences']):
        a = word >> (j*width) & ((1 << width)-1)
        masks.extend((a,a^u))
    return masks,word >> (width*len(family['differences']))


def difference_envelope(quadratic,width,old,wanted,directions):
    """Exact necessary span for ANY number of pairs with differences in U.

    For u in span(U), Q(u) is a sum of basis Q's and cross terms. Hence
    every paired clique sum lies in span(old,Q(U_basis),cross(U_basis,V)).
    An outside result includes a literal independently replayed GF2 dual.
    """
    directions = tuple(directions)
    if (type(width) is not int or not 1 <= width <= 48 or not 1 <= len(directions) <= 64
            or any(type(u) is not int or not 0 < u < 1 << width or u.bit_count()%2 for u in directions)
            or len(old) > 128 or any(type(v) is not int or v < 0 for v in old)
            or type(wanted) is not int or wanted < 0):
        raise ValueError('bounded even pair-difference bank required')
    rows = pair_rows(quadratic,width)
    U = BinarySpan(directions)
    basis = [v[0] for _,v in sorted(U.basis.items())]
    columns = [*old,*[clique(rows,u) for u in basis],
               *[v for u in basis for v in cross_columns(rows,u)]]
    space = BinarySpan(tuple(columns))
    residual,word = space.reduce(wanted)
    result = dict(difference_space_rank=len(basis),difference_space_basis=basis,
        envelope_rank=len(space.basis),envelope_columns=len(columns),
        scope='ANYnumberofparallelcountpairswhosemaskdifferenceslieinTHISU;oldselectorcountunbounded. NOTallQUBOsorallunpairedcountfamilies.')
    if residual:
        dual = 1 << (residual.bit_length()-1)
        for pivot in sorted(space.basis):
            if (dual&space.basis[pivot][0]).bit_count()%2:
                dual ^= 1 << pivot
        if any((dual&col).bit_count()%2 for col in columns) or (dual&wanted).bit_count()%2 != 1:
            raise ValueError('paired difference-envelope dual failed original exact replay')
        result.update(status='target_OUTSIDE_paired_difference_space_envelope',dual=dual,
                      exact_original_columns_annihilated=True,exact_target_separated=True)
    else:
        replay = 0
        for i,col in enumerate(columns):
            if word >> i & 1:
                replay ^= col
        if replay != wanted:
            raise ValueError('paired difference-envelope witness failed exact replay')
        result.update(status='target_IN_paired_difference_space_envelope_NEEDS_bounded_pair_factorization',
                      linear_envelope_witness=word)
    return result
