"""Exact witness grammar for simultaneous quadratic fiber preferences.

If a nonnegative ideal QUBO covers every fiber, Q + epsilon * word has a
unique minimum in each fiber and that minimum is still a Q-zero, for some
sufficiently small positive epsilon. The word perturbation is linear in
the changed coordinates. Therefore some zero section satisfies all strict
quadratic score comparisons. Arbitrary zero sections need NOT satisfy them.

This is an existence-preserving selector grammar, not a universal zero-set
constraint and not a sufficient test for an ideal QUBO. Comparison-score
parameters are search variables, never physical QUBO bits.
"""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
import numpy as np


def compile_preferences(groups, variables):
    if type(variables) is not int or not 1 <= variables <= 16 or not groups:
        raise ValueError('bounded nonempty native fibers required')
    groups = [list(map(int, group)) for group in groups]
    flat = [word for group in groups for word in group]
    if (len(flat) > 2048 or len(flat) != len(set(flat)) or
        any(not group or group != sorted(set(group)) for group in groups) or
        any(not 0 <= word < 1 << variables for word in flat)):
        raise ValueError('bounded disjoint ordered fibers required')
    mask = 0
    for group in groups:
        for word in group:
            mask |= word ^ group[0]
    terms = [[i] for i in range(variables) if mask >> i & 1]
    terms += [[i, j] for i in range(variables) for j in range(i + 1, variables)
              if mask >> i & 1 or mask >> j & 1]
    return dict(variables=variables, groups=groups, score_terms=terms,
                changed_axes=[i for i in range(variables) if mask >> i & 1],
                strict_quadratic_preference_grammar_is_WLOG_for_existence=True,
                NOT_a_claim_that_all_zero_sections_admit_strict_preferences=True,
                NOT_a_sufficient_QUBO_condition=True)


def score_features(grammar, words):
    return np.asarray([[int(all(word >> axis & 1 for axis in term))
                        for term in grammar['score_terms']] for word in words], dtype=np.int64)


def comparison_rows(grammar, chosen):
    if len(chosen) != len(grammar['groups']):
        raise ValueError('one preferred word per fiber required')
    records = []
    for index, (group, preferred) in enumerate(zip(grammar['groups'], chosen)):
        if preferred not in group:
            raise ValueError('preferred word outside its fiber')
        records.extend((index, int(preferred), other) for other in group if other != preferred)
    if not records:
        return np.empty((0, len(grammar['score_terms'])), dtype=np.int64), records
    preferred = score_features(grammar, [row[1] for row in records])
    alternatives = score_features(grammar, [row[2] for row in records])
    return alternatives - preferred, records


def verify_preference_conflict(grammar, proof, selectors):
    records = proof['comparisons']; weights = proof['positive_integer_weights']
    if (not records or len(records) != len(weights) or
        any(type(weight) is not int or weight <= 0 or weight.bit_length() > 1024 for weight in weights)):
        raise ValueError('positive exact comparison dependence required')
    chosen = {}; seen = set()
    for row in records:
        if len(row) != 3 or any(type(value) is not int for value in row):
            raise ValueError('integer preference comparison required')
        group, preferred, alternative = row
        if not 0 <= group < len(grammar['groups']):
            raise ValueError('preference group out of range')
        if preferred == alternative or any(word not in grammar['groups'][group] for word in (preferred, alternative)):
            raise ValueError('comparison does not use two actual fiber words')
        if group in chosen and chosen[group] != preferred:
            raise ValueError('conflict assumes inconsistent preferred words')
        if tuple(row) in seen:
            raise ValueError('duplicate comparison')
        seen.add(tuple(row)); chosen[group] = preferred
    A = score_features(grammar, [row[2] for row in records]) - score_features(grammar, [row[1] for row in records])
    if any(sum(weight * int(row[j]) for weight, row in zip(weights, A)) for j in range(A.shape[1])):
        raise ValueError('quadratic preference dependence is not exactly zero')
    if proof['strict_margin_contradiction'] != sum(weights):
        raise ValueError('preference strict margin changed')
    if proof['learned_clause'] != [-selectors[chosen[index]] for index in sorted(chosen)]:
        raise ValueError('preference selector clause changed')
    if proof.get('valid_only_in_strict_quadratic_preference_grammar') is not True:
        raise ValueError('preference conflict is not a universal quadratic zero conflict')
    return True


def recover_preference_conflict(grammar, records, dual, selectors):
    values = -np.asarray(dual, dtype=float); scale = float(np.max(abs(values), initial=0))
    if not np.isfinite(scale) or scale <= 0:
        return None
    positions = np.flatnonzero(abs(values) > scale * 1e-9)
    if len(positions) > 256:
        return None
    for normalizer in dict.fromkeys((1., scale, float(np.min(abs(values[positions]))))):
        for limit in (64, 256, 4096, 65536):
            fractions = [Fraction(float(values[i] / normalizer)).limit_denominator(limit) for i in positions]
            denominator = 1
            for fraction in fractions:
                denominator = lcm(denominator, fraction.denominator)
            if denominator.bit_length() > 256:
                continue
            weights = [int(value * denominator) for value in fractions]
            divisor = reduce(gcd, map(abs, weights))
            if not divisor:
                continue
            weights = [weight // divisor for weight in weights]
            comparisons = [list(records[int(i)]) for i in positions]
            selected = {row[0]: row[1] for row in comparisons}
            proof = dict(comparisons=comparisons, positive_integer_weights=weights,
                         strict_margin_contradiction=sum(weights),
                         learned_clause=[-selectors[selected[index]] for index in sorted(selected)],
                         valid_only_in_strict_quadratic_preference_grammar=True,
                         recovery_method='numeric_quadratic_preference_ray_exact_integer_check')
            try:
                verify_preference_conflict(grammar, proof, selectors)
            except ValueError:
                continue
            return proof
    return None
