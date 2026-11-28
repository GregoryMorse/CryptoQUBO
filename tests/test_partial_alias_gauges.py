from itertools import product
from compiler.partial_alias_gauges import partitions, refinements, best_capped_gauge
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import quotient_candidate, verify_shared_leaf, complement_shared_leaf


def test_small_class_set_partitions_are_canonical_and_complete():
    for n, bell in [(1, 1), (2, 2), (3, 5), (4, 15), (5, 52)]:
        rows = list(partitions(range(n)))
        canonical = {tuple(sorted(tuple(sorted(block)) for block in p)) for p in rows}
        assert len(rows) == len(canonical) == bell


def test_exact_refinement_retains_all_unit_pairs_without_hidden_auxiliaries():
    source = load_modular_cache()[16, 1, False]
    candidates = list(refinements(16, source, 1))
    assert candidates
    for leaf in candidates:
        if leaf['auxiliary_bits']:
            continue
        assert leaf['variables'] == quotient_candidate(16, source)['variables'] + 1
        assert verify_shared_leaf(leaf)['unit_pairs'] == 8


def test_vectorized_capped_gauge_matches_scalar_enumeration():
    source = load_modular_cache()[16, 1, False]
    leaf = quotient_candidate(16, source); n = leaf['variables']
    answer = best_capped_gauge(leaf, cap=2, batch=3)
    rows = []
    for mask in range(1 << n):
        q = complement_shared_leaf(leaf, mask)['coefficients']
        rank = (max(map(abs, q)), sum(v != 0 for v in q), sum(map(abs, q)), mask)
        if rank[0] <= 2:
            rows.append(rank)
    assert tuple(answer['best_rank']) == min(rows)
    assert answer['eligible_masks'] == len(rows)
    assert verify_shared_leaf(answer['candidate'])['unit_pairs'] == 8
