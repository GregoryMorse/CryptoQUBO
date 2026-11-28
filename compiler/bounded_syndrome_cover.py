"""Exact minimum-cardinality cover up to eight generators, independent of rank.

Two subsets of size <=4 represent every cover of size <=8. For each XOR
syndrome retain a minimum-weight subset; replacing either half cannot make
the symmetric-difference cover larger. No zero-selector kernel is discarded
from a RANGE solve here: this routine handles already verified count forms.
"""
from itertools import combinations


def minimum_cover(generators, target):
    generators = tuple(generators)
    if (not 1 <= len(generators) <= 64 or len(set(generators)) != len(generators)
            or any(type(v) is not int or not 0 < v < 1 << 128 for v in generators)
            or type(target) is not int or not 0 <= target < 1 << 128):
        raise ValueError('one to 64 distinct bounded nonzero exact syndrome generators required')
    table = {0: 0}
    for weight in range(1, min(4, len(generators))+1):
        for indices in combinations(range(len(generators)), weight):
            code = word = 0
            for i in indices:
                code ^= generators[i]
                word |= 1 << i
            # Enumeration is in nondecreasing weight order, so first is minimal.
            table.setdefault(code, word)
    best = None
    for code, word in table.items():
        other = table.get(code ^ target)
        if other is not None:
            cover = word ^ other
            if best is None or (cover.bit_count(), cover) < (best.bit_count(), best):
                best = cover
    if best is None:
        return dict(status='no_cover_of_at_most_eight_IN_supplied_generator_bank', word=None,
                    exact_half_states=len(table), independent_of_full_rank_exponential=True)
    code = 0
    for i, value in enumerate(generators):
        if best >> i & 1:
            code ^= value
    if code != target:
        raise ValueError('meet-in-middle word lost its exact supplied syndrome')
    return dict(status='exact_minimum_supplied_cover_at_most_eight', word=best,
                minimum=best.bit_count(), exact_half_states=len(table),
                independent_of_full_rank_exponential=True)
