"""Simultaneous pair differences in a dual-enriched low-dimensional subspace.

No listing of all2**dim(U) directions. Every pair difference is symbolic
in the SAME independent U basis. The quadratic equations use
Q(v)=sum(t_i Q(u_i))+sum(t_i t_j cross(u_i,u_j)) and cross(a,v).
Only actual count outputs are charged; parity coordinates are search bits.
An optional odd unpaired mask is genuinely free, not confined to the
paired difference subspace; even-family envelope obstructions do not apply.
"""
from itertools import combinations
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.one_new_count_geometry import complement_taxonomy,_solve_prepared
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def _less(c,left,right):
    equal = c.truth
    for a,b in zip(reversed(left),reversed(right)):
        c.add([-equal,-a,b])
        equal = c.conjunction(equal,-c.xor(a,b))
    c.add([-equal])


def build(g,basis,*,pairs=2,retained=2,required_coordinate=None,unpaired=0):
    from pysat.card import CardEnc,EncType
    n,m = g['n'],len(g['forms'])
    basis = tuple(basis)
    if (type(pairs) is not int or not 2 <= pairs <= 4 or type(unpaired) is not int or unpaired not in (0,1)
            or 2*pairs+unpaired > 8 or type(retained) is not int or not 0 <= retained <= 6
            or not 1 <= len(basis) <= 20 or any(type(u) is not int or not 0 < u < 1 << n or u.bit_count()%2 for u in basis)
            or required_coordinate is not None and (type(required_coordinate) is not int or not 0 <= required_coordinate < len(basis))):
        raise ValueError('bounded independent even difference subspace required')
    U = BinarySpan(basis)
    if len(U.basis) != len(basis):
        raise ValueError('independent difference subspace basis required')
    taxonomy = complement_taxonomy(g)
    rows = pair_rows(g['q'],n)
    k = len(basis)
    primary = pairs*(n+k)+unpaired*n+m
    c = WeightedRangeCNF(primary,maximum_variables=60000)
    anchors = [[j*n+i+1 for i in range(n)] for j in range(pairs)]
    singleton = list(range(pairs*n+1,(pairs+unpaired)*n+1))
    coords = [[(pairs+unpaired)*n+j*k+i+1 for i in range(k)] for j in range(pairs)]
    selectors = list(range(pairs*(n+k)+unpaired*n+1,primary+1))
    card = CardEnc.atmost(lits=selectors,bound=min(retained,m),top_id=c.top,encoding=EncType.seqcounter)
    c.top = max(c.top,card.nv)
    for clause in card.clauses:
        c.add(clause)
    masks = []
    contributions = []
    if unpaired:
        masks.append(singleton)
        contributions.extend((c.conjunction(singleton[i],singleton[j]),col)
                             for (i,j),col in zip(g['pairs'],g['q']) if col)
    cross = [cross_columns(rows,u) for u in basis]
    for j,t in enumerate(coords):
        c.add(t)  # Nonzero difference; duplicates within a pair are dominated.
        second = []
        for i,a in enumerate(anchors[j]):
            value = a
            for z,u in zip(t,basis):
                if u >> i & 1:
                    value = c.xor(value,z)
            second.append(value)
        masks.extend((anchors[j],second))
        contributions.extend((z,clique(rows,u)) for z,u in zip(t,basis))
        for i,h in combinations(range(k),2):
            column = 0
            for axis in range(n):
                if basis[h] >> axis & 1:
                    column ^= cross[i][axis]
            if column:
                contributions.append((c.conjunction(t[i],t[h]),column))
        for a,axis in zip(anchors[j],range(n)):
            for z,col in zip(t,[v[axis] for v in cross]):
                if col:
                    contributions.append((c.conjunction(a,z),col))
    contributions.extend(zip(selectors,g['old']))
    equations = []
    for bit in range(g['quadratic_care_rank']):
        equations.append(([literal for literal,col in contributions if col >> bit & 1],
                          bool(g['wanted'] >> bit & 1)))
    # Constant complement derivative + odd old masks force XOR(even masks)=0.
    # Enforce the independent-subspace-coordinate equations, retaining ALL
    # even-pair cancellation branches rather than assuming all masks odd.
    even = []
    for row in anchors:
        parity = -c.truth
        for x in row:
            parity = c.xor(parity,x)
        even.append(-parity)
    for i in range(k):
        equations.append(([c.conjunction(e,t[i]) for e,t in zip(even,coords)],False))
    if required_coordinate is not None:
        c.add([t[required_coordinate] for t in coords])
    paired_masks = masks[1:] if unpaired else masks
    if unpaired:
        equations.append((singleton,True))  # Explicit odd-singleton branch.
    for left,right in zip(paired_masks[::2],paired_masks[1::2]):
        _less(c,left,right)
    for left,right in zip(anchors,anchors[1:]):
        _less(c,left,right)  # Every pair has the same subspace freedom.
    for left,right in combinations(masks,2):
        c.add([c.xor(a,b) for a,b in zip(left,right)])
    return dict(cnf=c,equations=equations,masks=masks,selectors=selectors,anchors=anchors,singleton=singleton,
        direction_coordinates=coords,description=dict(difference_basis=list(basis),
            pairs=pairs,new_count_outputs=2*pairs+unpaired,odd_unpaired_states=unpaired,retained_count_limit=retained,
            coefficient_geometry_primary_unknowns=primary,direction_unknowns=pairs*k,
            all_U_differences_symbolic=True,all_count_outputs_physically_charged=True,
            required_coordinate_used=required_coordinate,exact_complement_taxonomy=taxonomy))


def solve(g,problem,basis,package=None,*,pairs=2,retained=2,seconds=15,range_oracle=None,
          required_coordinate=None,backend='native_xor',unpaired=0):
    if backend not in ('native_xor','cnf'):
        raise ValueError('bounded native-XOR or independent CNF backend required')
    model = build(g,basis,pairs=pairs,retained=retained,required_coordinate=required_coordinate,unpaired=unpaired)
    if backend == 'cnf':
        c = model['cnf']
        for literals,rhs in model['equations']:
            signal = -c.truth
            for literal in literals:
                signal = c.xor(signal,literal)
            c.add([signal if rhs else -signal])
        model['equations'] = []
    actual = dict(g,new_outputs=2*pairs+unpaired,retained=retained,at_most=True,mask_mode='unrestricted')
    return _solve_prepared(problem,actual,seconds=seconds,range_seconds=3,backend=backend,
        native_package=package,flatten_native_equations=backend=='native_xor',range_oracle=range_oracle,_model=model)
