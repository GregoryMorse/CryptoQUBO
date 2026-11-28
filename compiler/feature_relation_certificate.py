"""Independent monotone-clause reconstruction from literal row pairings.

Does NOT import the feature selector or its partition/equivalence encoder.
All-even groups admit a perfect matching; a selected feature must split at
least one pair of EVERY such matching. Individual stored matchings provide
weaker but sound clauses. Actual affine-coordinate/carry parities are replayed.
"""
from math import comb
import numpy as np


def matchings(rows):
    if not rows:
        yield ()
        return
    a = rows[0]
    for j in range(1, len(rows)):
        for tail in matchings((*rows[1:j], *rows[j+1:])):
            yield ((a, rows[j]), *tail)


def rebuild(B, target, result):
    from pysat.card import CardEnc, EncType
    B = np.asarray(B, dtype=np.int64)
    if (B.ndim != 2 or not 1 <= B.shape[1] <= 40 or not 1 <= len(B) <= 8192
            or np.any((B != 0) & (B != 1)) or type(target) is not int or not 0 <= target < 1 << len(B)
            or result['point'] is not None or not result['complete_iterator']):
        raise ValueError('complete native negative on an exact Boolean chart required')
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    def evaluate(forms, maximum):
        if (not forms or len({tuple(f) for f in forms}) != len(forms)
                or any(len(f) != A.shape[1] or any(type(v) is not int for v in f) for f in forms)):
            raise ValueError('distinct literal exact feature forms required')
        values = A @ np.asarray(forms, dtype=np.int64).T
        if np.any((values < 0) | (values > maximum)):
            raise ValueError('feature range replay failed')
        return values
    C = evaluate(result['count_forms'], 3)
    V = evaluate(result['wire_forms'], 1) if result['wire_forms'] else np.empty((len(B), 0), dtype=np.int64)
    F = np.column_stack((C, V))
    kc, kw = result['required_counts'], result['required_Boolean_ports']
    if (kc not in (3, 4) or kw not in (0, 1, 2) or 2*kc+kw > 8
            or len(C.T) < kc or len(V.T) < kw
            or result['count_combinations'] != comb(C.shape[1], kc)
            or result['wire_combinations'] != comb(V.shape[1], kw)):
        raise ValueError('exact declared feature-family cardinalities required')
    top = F.shape[1]
    clauses = []
    for literals, bound in ((list(range(1, C.shape[1]+1)), kc),
                             (list(range(C.shape[1]+1, F.shape[1]+1)), kw)):
        if literals:
            card = CardEnc.equals(lits=literals, bound=bound, top_id=top, encoding=EncType.seqcounter)
            top = card.nv
            clauses.extend(card.clauses)
    cuts = set()
    pairings_replayed = 0
    for trade in result['trades']:
        rows = trade['rows']
        if (not rows or len(rows) % 2 or len(set(rows)) != len(rows)
                or any(type(r) is not int or not 0 <= r < len(B) for r in rows)
                or np.any(B[rows].sum(axis=0) % 2) or sum(target >> r & 1 for r in rows) % 2 != 1):
            raise ValueError('trade does not annihilate original physical coordinates/separate carry')
        if trade['encoding'] == 'literal_even_group_matching_monotone_cut':
            pairing_list = [trade['paired_original_rows']]
        else:
            if len(rows) > 10:
                raise ValueError('independent all-matching reconstruction limited toten trade rows')
            pairing_list = matchings(tuple(rows))
        for pairing in pairing_list:
            if sorted(r for p in pairing for r in p) != sorted(rows) or any(len(p) != 2 for p in pairing):
                raise ValueError('literal pairing does not cover original trade rows exactly once')
            split = np.zeros(F.shape[1], dtype=bool)
            for a, b in pairing:
                split |= F[a] != F[b]
            clause = tuple(int(i)+1 for i in np.flatnonzero(split))
            cuts.add(clause)
            pairings_replayed += 1
    clauses.extend(map(list, sorted(cuts)))
    if len(clauses) > 100000 or sum(map(len, clauses)) > 4000000:
        raise ValueError('independent finite CNF literal allocation guard reached')
    return dict(clauses=clauses, variables=top, literal_matching_clauses=len(cuts),
        original_row_trades_replayed=len(result['trades']), literal_pairings_replayed=pairings_replayed,
        declared_feature_contexts=comb(C.shape[1], kc)*comb(V.shape[1], kw),
        method='independent literal pair differences and cardinalities;no production partition/equivalence encoding')
