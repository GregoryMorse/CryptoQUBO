"""Scalar exact Farkas replay for an affine native decoder with free modes.

A positive combination of necessary energy inequalities, plus arbitrary
required-zero equations, has zero moments through degree two but positive
RHS. This excludes this required zero chart, not other representatives or
the arithmetic decoder in general. No LP status or kernel basis is trusted.
"""
from itertools import combinations
from .decoder_parity_quotient import decode


def feature_row(word, width):
    if type(word) is not int or not 0 <= word < 1 << width:
        raise ValueError('literal bounded native word required')
    bits = [(word >> i) & 1 for i in range(width)]
    return bits + [bits[i]*bits[j] for i, j in combinations(range(width), 2)] + [1]


def valid_all_free(word, decoder, width):
    free = len(decoder['left_weights'])-width
    if (not 1 <= width <= 40 or not 0 <= free <= 3
            or len(decoder['left_weights']) != len(decoder['right_weights'])):
        raise ValueError('bounded joint affine decoder required')
    for high in range(1 << free):
        a, b = decode(word | (high << width), decoder)
        if a*b % decoder['modulus'] != decoder.get('target', 1):
            return False
    return True


def verify(proof, decoder, width, required_zeros):
    moments = [0]*(width*(width+1)//2+1); rhs = 0
    allowed = set(required_zeros)
    for key, zeros in (('inequality_word_weights', False), ('zero_word_weights', True)):
        seen = set()
        for word, weight in proof[key]:
            if (type(word) is not int or type(weight) is not int or not weight
                    or word in seen or (not zeros and weight < 0)
                    or (zeros and word not in allowed)):
                raise ValueError('invalid sparse native moment multiplier')
            seen.add(word); row = feature_row(word, width)
            valid = valid_all_free(word, decoder, width)
            if zeros and not valid:
                raise ValueError('required zero is invalid in a free arithmetic mode')
            for i, value in enumerate(row):
                moments[i] += weight*value
            if not zeros:
                rhs += weight*int(not valid)
    if any(moments) or rhs <= 0:
        raise ValueError('exact moment cancellation and positive RHS required')
    return dict(status='exact_fixed_native_zero_chart_infeasible',
                positive_rhs=rhs, all_quadratic_moments_cancel_exactly=True,
                all_affine_offsets_and_free_modes_replayed=True,
                other_charts_or_the_decoder_in_general_NOT_excluded=True)
