"""Linear count-pair geometry with fixed differences and exact complement norm.

This is a finite-family scout, not a radix or integer-range certificate.
Unlike the symbolic-U master, different fixed pair types are NOT exchangeable.
Only pairs with the same difference may have their anchors ordered.
"""
from itertools import combinations
from compiler.two_count_clique_linearization import pair_rows, cross_columns, clique, linear_family
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.one_new_count_geometry import complement_taxonomy, _solve_prepared
from compiler.subspace_pair_count_master import _less
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def prepare_bank(quadratic, width, old, directions):
    directions = tuple(directions)
    if (type(width) is not int or not 1 <= width <= 48 or len(old) > 128
            or not 1 <= len(directions) <= 64 or len(set(directions)) != len(directions)
            or any(type(u) is not int or not 0 < u < 1 << width or u.bit_count()%2 for u in directions)):
        raise ValueError('bounded distinct even fixed differences required')
    rows = pair_rows(quadratic, width)
    if any(type(v) is not int or v < 0 for v in old):
        raise ValueError('literal old count signatures required')
    # The low width bits enforce XOR(even count masks)=0.  A pair with
    # difference u contributes (1+parity(anchor))*u to that derivative.
    return dict(width=width, rows=rows, old=[v << width for v in old], directions=directions,
        columns=[[(v << width)^u for v in cross_columns(rows,u)] for u in directions],
        offsets=[(clique(rows,u) << width)^u for u in directions])


def scout(bank, wanted, indices, *, retained=1):
    """Exact zero/one-old-state filter; all anchor null directions survive."""
    if (type(wanted) is not int or wanted < 0 or not 1 <= len(indices) <= 3
            or any(type(i) is not int or not 0 <= i < len(bank['directions']) for i in indices)
            or retained not in (0,1)):
        raise ValueError('bounded fixed-pair linear scout with zero/one old state required')
    columns = [v for i in indices for v in bank['columns'][i]]
    target = wanted << bank['width']
    for i in indices:
        target ^= bank['offsets'][i]
    span = BinarySpan(tuple(columns))
    possible = []
    for old_index in [None, *(range(len(bank['old'])) if retained else ())]:
        adjusted = target ^ (0 if old_index is None else bank['old'][old_index])
        remainder, word = span.reduce(adjusted)
        if not remainder:
            possible.append(dict(old_index=old_index, anchor_word=word))
    return dict(linear_feasible=bool(possible), anchor_rank=len(span.basis),
        solutions=possible, integer_range_NOT_checked=True,
        exact_complement_norm_included=True)


def build(g, differences, *, retained=1):
    return _build(g,differences,retained=retained,maximum_pairs=3)


def build_four_pairs(g,differences):
    if len(differences)!=4:raise ValueError('explicit four-pair/eight-output profile required')
    return _build(g,differences,retained=0,maximum_pairs=4)


def _build(g,differences,*,retained,maximum_pairs):
    from pysat.card import CardEnc, EncType
    differences = tuple(differences)
    n, m, pairs = g['n'], len(g['forms']), len(differences)
    if (maximum_pairs not in (3,4) or not 1 <= pairs <= maximum_pairs
            or type(retained) is not int or not 0 <= retained <= 6
            or 2*pairs+retained > 8 or any(type(u) is not int or not 0 < u < 1 << n
                or u.bit_count()%2 for u in differences)):
        raise ValueError('bounded even fixed pairs and physical output budget required')
    taxonomy = complement_taxonomy(g)
    bank = prepare_bank(g['q'],n,g['old'],sorted(set(differences)))
    lookup = {u:i for i,u in enumerate(bank['directions'])}
    indices = [lookup[u] for u in differences]
    columns = [v for i in indices for v in bank['columns'][i]] + bank['old']
    target = g['wanted'] << n
    for i in indices:
        target ^= bank['offsets'][i]
    primary = pairs*n+m
    c = WeightedRangeCNF(primary,maximum_variables=60000)
    anchors = [[j*n+i+1 for i in range(n)] for j in range(pairs)]
    selectors = list(range(pairs*n+1,primary+1))
    card = CardEnc.atmost(lits=selectors,bound=min(retained,m),top_id=c.top,encoding=EncType.seqcounter)
    c.top = max(c.top,card.nv)
    for clause in card.clauses:
        c.add(clause)
    masks = []
    for anchor,u in zip(anchors,differences):
        second = [-a if u >> i & 1 else a for i,a in enumerate(anchor)]
        masks.extend((anchor,second))
        # The largest differing bit decides anchor < anchor XOR u.
        c.add([-anchor[u.bit_length()-1]])
    # Different fixed pair differences cannot be exchanged: sorting ALL
    # anchors (as in a symbolic common-U master) would remove valid solutions.
    for i,j in combinations(range(pairs),2):
        if differences[i] == differences[j]:
            _less(c,anchors[i],anchors[j])
    for mask in masks:
        c.add(mask)  # A zero parity mask has only an affine high bit.
    for left,right in combinations(masks,2):
        c.add([c.xor(a,b) for a,b in zip(left,right)])
    literals = [*[v for a in anchors for v in a],*selectors]
    rank = max([target.bit_length(),*[v.bit_length() for v in columns]],default=0)
    equations = [([x for x,v in zip(literals,columns) if v >> bit & 1],bool(target >> bit & 1))
                 for bit in range(rank)]
    family = linear_family(columns,target)
    return dict(cnf=c,equations=equations,masks=masks,selectors=selectors,anchors=anchors,
        description=dict(fixed_differences=list(differences),new_count_outputs=2*pairs,
            retained_count_limit=retained,all_geometry_equations_linear=True,
            exact_complement_taxonomy=taxonomy,
            full_linear_nullity=None if family is None else len(family[1]),
            anchor_ordering_ONLY_with_identical_differences=True,
            all_anchor_null_directions_retained=True))


def solve(g, problem, differences, package=None, *, retained=1, seconds=15,
          range_oracle=None, backend='native_xor'):
    model=build(g,differences,retained=retained)
    return _solve(g,problem,differences,model,package,retained=retained,seconds=seconds,
                  range_oracle=range_oracle,backend=backend)


def solve_four_pairs(g,problem,differences,package=None,*,seconds=15,range_oracle=None,backend='native_xor'):
    model=build_four_pairs(g,differences)
    return _solve(g,problem,differences,model,package,retained=0,seconds=seconds,
                  range_oracle=range_oracle,backend=backend)


def _solve(g,problem,differences,model,package,*,retained,seconds,range_oracle,backend):
    if backend not in ('native_xor','cnf'):
        raise ValueError('native XOR or independent CNF backend required')
    if backend == 'cnf':
        c = model['cnf']
        for literals,rhs in model['equations']:
            signal = -c.truth
            for x in literals:
                signal = c.xor(signal,x)
            c.add([signal if rhs else -signal])
        model['equations'] = []
    actual = dict(g,new_outputs=2*len(differences),retained=retained,at_most=True,
                  mask_mode='unrestricted')
    return _solve_prepared(problem,actual,seconds=seconds,range_seconds=3,backend=backend,
        native_package=package,flatten_native_equations=backend=='native_xor',
        range_oracle=range_oracle,_model=model)
