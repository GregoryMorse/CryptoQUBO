"""Exact minimal-Hamming-weight enrichment of an excluded pair-difference U.

No SAT or coefficient search: the saved dual selects physical even pairs
that can break it, then exact GF2 reduction decides whether U+<e_i+e_j>
actually contains the target in its paired envelope. Inside is necessary,
not a bounded-state factorization or integer count certificate.
"""
from itertools import combinations
from compiler.paired_count_span import difference_envelope
from compiler.two_count_clique_linearization import pair_rows,cross_columns,clique
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def physical_pair_extensions(quadratic,width,old,wanted,directions):
    original = difference_envelope(quadratic,width,old,wanted,directions)
    if not original['status'].startswith('target_OUTSIDE'):
        return dict(status='source_envelope_already_contains_target',source_envelope=original,
                    physical_pairs_tested=0,inside_extensions=[])
    rows = pair_rows(quadratic,width)
    basis = original['difference_space_basis']
    U = BinarySpan(tuple(basis))
    columns = [*old,*[clique(rows,u) for u in basis],
               *[v for u in basis for v in cross_columns(rows,u)]]
    space = BinarySpan(tuple(columns))
    target = space.reduce(wanted)[0]
    dual = original['dual']
    M = [sum(((dual&v).bit_count()%2) << j for j,v in enumerate(row)) for row in rows]
    for u in basis:
        product = 0
        for i,col in enumerate(M):
            if u >> i & 1:
                product ^= col
        if product or (dual&clique(rows,u)).bit_count()%2:
            raise ValueError('source difference U is not in the exact dual radical')
    inside = []
    outside_U = breaking = 0
    rank_counts = {}
    for i,j in combinations(range(width),2):
        u = (1 << i)|(1 << j)
        if not U.reduce(u)[0]:
            continue
        outside_U += 1
        q = rows[i][j]
        if not M[i]^M[j] and not (dual&q).bit_count()%2:
            continue  # The original replayed dual still separates this entire U+u.
        breaking += 1
        raw = [q,*[a^b for a,b in zip(rows[i],rows[j])]]
        reduced = [space.reduce(v)[0] for v in raw]
        extra = BinarySpan(tuple(reduced))
        gain = len(extra.basis)
        rank_counts[gain] = rank_counts.get(gain,0)+1
        if extra.reduce(target)[0]:
            continue
        check = difference_envelope(quadratic,width,old,wanted,[*basis,u])
        if not check['status'].startswith('target_IN') or check['envelope_rank'] != len(space.basis)+gain:
            raise ValueError('dual-guided extension failed independent whole-envelope replay')
        inside.append(dict(axes=[i,j],direction=u,new_direction_space_rank=len(basis)+1,
            expanded_envelope_rank=check['envelope_rank'],envelope_witness=check['linear_envelope_witness'],
            bounded_pair_factorization_and_integer_range_STILL_required=True))
    return dict(status='dual_guided_weight2_extensions_FOUND' if inside else
        'NO_single_weight2_extension_closes_THIS_envelope',source_envelope=original,
        physical_pairs_tested=width*(width-1)//2,physical_pairs_outside_U=outside_U,
        physical_pairs_breaking_original_dual=breaking,dual_alternating_matrix_rank=len(BinarySpan(tuple(M)).basis),
        dual_alternating_columns=M,extension_rank_gain_histogram=rank_counts,inside_extensions=inside,
        exact_dual_radical_and_each_inside_whole_envelope_replayed=True,
        scope='ALLsinglephysicalweight2extensionsofTHISU. No claimaboutmultiextensions,higherweightdirections,allQUBOs,orcountlabelability.')
