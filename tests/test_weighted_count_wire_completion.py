from itertools import combinations_with_replacement, product
import numpy as np
from compiler.integer_count_range import prepare
from compiler.non_dyadic_count_packets import zero_codes
from compiler.three_count_wire_completion import geometry
from compiler.weighted_count_wire_completion import (completion_context, root_geometry, root_witness,
    output_codes, two_readout_root_weights, word_with_wire_minor)
from compiler.three_count_wire_completion import linear_space


def fixture():
    B = np.asarray([[w >> j & 1 for j in range(2)] for w in range(4)], dtype=np.int64)
    p = prepare(B)
    old = np.column_stack((B[:, 0]*B[:, 1], B[:, 0], B[:, 1]))
    return completion_context(p, old)


def space(result):
    if result['status'] != 'exact_GF2_affine_space':
        return set()
    words = {result['particular']}
    for vector in result['nullspace']:
        words |= {w ^ vector for w in tuple(words)}
    return words


def test_arbitrary_weight_geometry_matches_literal_exhaustive_completions():
    ctx = fixture(); p = ctx['problem']; old = ctx['old']
    totals = ([0, 1, 5, 6], [1, 2, 3, 5], [2, 3, 3, 4], [0, 3, 6, 9])
    for weights, values in product(combinations_with_replacement(range(2, 9), 2), totals):
        U = np.asarray(values, dtype=np.int64)
        shift = (sum(weights)-int(max(U)))//2
        result = root_geometry(ctx, U, weights, shift=shift)
        actual = space(result)
        expected = set()
        for word in range(64):
            minor = np.asarray([word >> j & 1 for j in range(3)], dtype=np.int64)
            # Geometry uses parity heights only; the witness has stronger heights.
            heights = p['C'] @ minor % 2
            wire = p['numerator'] @ minor
            if (2*wire[0]+sum(wire[1:])) % 2 != 1:
                continue
            codes = [zero_codes(int(u)+int(w)+shift, weights) for u, w in zip(U, heights)]
            if not all(codes):
                continue
            output = np.asarray([c[0].bit_count() % 2 for c in codes], dtype=np.int64)
            selectors = np.asarray([word >> (3+j) & 1 for j in range(3)], dtype=np.int64)
            target = old @ selectors % 2
            phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
            if np.any(output ^ target ^ (p['A'] @ phase % 2)):
                continue
            expected.add(word)
            if selectors.sum() >= 3:
                found = root_witness(ctx, U, weights, word, shift=shift)
                assert (found is not None) == bool(np.all((p['C'] @ minor == 0) | (p['C'] @ minor == 1))
                    and 2*wire[0]+sum(wire[1:]) == 1)
        assert actual == expected
        fast = root_geometry(ctx, U, weights, shift=shift, productive_only=True)
        if fast['status'] == 'exact_no3plus_old_subset_in_prefix':
            assert not any((word >> 3).bit_count() >= 3 for word in expected)
        else:
            assert space(fast) == expected


def test_generic_geometry_reproduces_adjacent_specialization():
    ctx = fixture()
    for values, gap in product(([0, 3, 6, 9], [1, 3, 6, 8], [3, 4, 5, 6]), range(2, 8)):
        U = np.asarray(values, dtype=np.int64)
        assert space(root_geometry(ctx, U, (gap, gap+1), shift=gap-4)) == space(geometry(ctx, U, gap))


def test_binary_two_count_signature_and_global_complement():
    for U, wire in product(range(7), (0, 1)):
        codes = zero_codes(U+wire, (2, 4))
        assert len(codes) == 1
        expected = int(2 <= U <= 5) ^ (wire * int(U in (1, 5)))
        assert codes[0].bit_count() % 2 == expected
        other = zero_codes(6-U+1-wire, (2, 4))
        assert other == (3 ^ codes[0],)


def test_early_contradictions_and_full_space_check_scope():
    B = np.asarray([[w >> j & 1 for j in range(7)] for w in range(128)], dtype=np.int64)
    old = np.column_stack((B[:, 0]*B[:, 1], B[:, 2]*B[:, 3], B[:, 4]*B[:, 5]))
    ctx = completion_context(prepare(B), old)
    U = np.full(len(B), 3, dtype=np.int64)
    result = root_geometry(ctx, U, (2, 4))
    assert result['status'] == 'exact_GF2_affine_space'
    assert result['source_rows_checked'] == len(B)
    assert not result['productive_old_subsets']


def test_three_output_counter_geometry_matches_all_minor_words():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    old = np.column_stack((B[:, 0]*B[:, 1], B[:, 0]*B[:, 2], B[:, 1]*B[:, 2],
                           B[:, 0]*B[:, 1]*B[:, 2]))
    ctx = completion_context(prepare(B), old); p = ctx['problem']
    for values in ([0, 1, 3, 4, 6, 7, 11, 12], [0, 3, 3, 6, 3, 6, 6, 9], [5]*8):
        U = np.asarray(values, dtype=np.int64)
        result = root_geometry(ctx, U, (2, 4, 8), shift=1)
        expected = set()
        for word in range(256):
            minor = np.asarray([word >> j & 1 for j in range(4)], dtype=np.int64)
            heights = p['C'] @ minor % 2; wire = p['numerator'] @ minor
            if (2*wire[0]+sum(wire[1:])) % 2 != 1:
                continue
            output = np.asarray([output_codes(int(u)+int(w)+1, (2, 4, 8))[0].bit_count() % 2
                                 for u, w in zip(U, heights)], dtype=np.int64)
            selectors = np.asarray([word >> (4+j) & 1 for j in range(4)], dtype=np.int64)
            target = old @ selectors % 2
            phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
            if np.any(output ^ target ^ (p['A'] @ phase % 2)):
                continue
            expected.add(word)
            if selectors.sum() == 4:
                found = root_witness(ctx, U, (2, 4, 8), word, shift=1)
                assert (found is not None) == bool(np.all((p['C'] @ minor == 0) | (p['C'] @ minor == 1))
                    and 2*wire[0]+sum(wire[1:]) == 1)
        assert space(result) == expected
        fast = root_geometry(ctx, U, (2, 4, 8), shift=1, productive_only=True)
        if fast['status'] == 'exact_no4plus_old_subset_in_prefix':
            assert not any((word >> 4).bit_count() >= 4 for word in expected)
        else:
            assert space(fast) == expected


def test_two_readout_large_weight_constant_output_exclusion():
    assert set(two_readout_root_weights()) == {(2, 3), (2, 5), (3, 4), (2, 7), (3, 6), (4, 5)}
    for weights in combinations_with_replacement(range(2, 9), 2):
        if sum(weights) % 2 == 0 or sum(weights) < 11:
            continue
        shift = (sum(weights)-7)//2
        for U, w in product(range(8), (0, 1)):
            S = U+w+shift
            assert 2 <= S <= sum(weights)-1
            assert all(code.bit_count() % 2 == 1 for code in zero_codes(S, weights))


def test_fixed_known_readout_plus_free_readout_matches_every_minor_assignment():
    raw = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    x, y, z = raw.T
    B = np.column_stack((raw, x*y))
    old = np.column_stack((x*y, x*z, y*z, x*y*z))
    ctx = completion_context(prepare(B), old); p = ctx['problem']
    # OR is an affine readout of an EXISTING product port: no new variable.
    known = x+y-B[:, 3]
    U = x+2*y+y+2*z+known
    assert set(known) == {0, 1}
    for weights in two_readout_root_weights():
        shift = (sum(weights)-7)//2
        result = root_geometry(ctx, U, weights, shift=shift)
        expected = set()
        for word in range(1 << (ctx['d']+ctx['k'])):
            minor = np.asarray([word >> j & 1 for j in range(ctx['d'])], dtype=np.int64)
            heights = p['C'] @ minor % 2; wire = p['numerator'] @ minor
            if (2*wire[0]+sum(wire[1:])) % 2 != 1:
                continue
            codes = [zero_codes(int(u)+int(w)+shift, weights) for u, w in zip(U, heights)]
            if not all(codes):
                continue
            output = np.asarray([code[0].bit_count() % 2 for code in codes], dtype=np.int64)
            selectors = np.asarray([word >> (ctx['d']+j) & 1 for j in range(ctx['k'])], dtype=np.int64)
            target = old @ selectors % 2
            phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
            if np.any(output ^ target ^ (p['A'] @ phase % 2)):
                continue
            expected.add(word)
            if selectors.sum() >= 3:
                found = root_witness(ctx, U, weights, word, shift=shift)
                assert (found is not None) == bool(np.all((p['C'] @ minor == 0) | (p['C'] @ minor == 1))
                    and 2*wire[0]+sum(wire[1:]) == 1)
        assert space(result) == expected


def test_fixed_wire_seeding_matches_all_small_projected_affine_spaces():
    import random
    rng = random.Random(2144)
    for _ in range(40):
        equations = [(rng.randrange(64), rng.randrange(2)) for _ in range(rng.randrange(7))]
        result = linear_space(equations, 6)
        if result['status'] != 'exact_GF2_affine_space':
            continue
        words = space(result)
        for low in range(8):
            found = word_with_wire_minor(result, low, 3)
            expected = {word for word in words if word & 7 == low}
            assert (found is not None) == bool(expected)
            if found is not None:
                assert found in expected
