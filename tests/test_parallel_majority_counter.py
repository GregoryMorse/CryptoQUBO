from itertools import product
import random
import numpy as np
import pytest
from compiler.parallel_majority_counter import (scalar_zeros, parity_mask, screen, prepare_pairs,
    minor_word, minor_projection, completions, fit_pairs, blocks)
from compiler.integer_count_range import prepare
from compiler.weighted_count_wire_completion import completion_context
from compiler.three_count_wire_completion import linear_space
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def pack(values):
    return sum(int(v) << i for i, v in enumerate(values))


def fixture():
    B = np.asarray([[w >> j & 1 for j in range(4)] for w in range(16)], dtype=np.int64)
    x0, x1, x2, x3 = B.T; S = x0+2*x1+2*x2+x3
    D = ((2 <= S) & (S <= 4)).astype(np.int64); target = D*(1 ^ x1 ^ x2)
    columns = [(1 << 16)-1, *map(pack, B.T), pack(target)]
    assert len(BinarySpan(tuple(columns)).basis) == 6
    chosen = []
    for mask in range(1, 16):
        value = np.prod(B[:, [j for j in range(4) if mask >> j & 1]], axis=1)
        if len(BinarySpan(tuple([*columns, pack(value)])).basis) > len(columns):
            columns.append(pack(value)); chosen.append(value)
        if len(chosen) == 4:
            break
    assert len(chosen) == 4
    last = target.copy()
    for v in chosen:
        last ^= v
    ctx = completion_context(prepare(B), np.column_stack((*chosen, last)))
    return ctx, pack(D), pack(x0), [dict(form=[0, 0, 1, 0, 0], truth=pack(x1)),
                                  dict(form=[0, 0, 0, 1, 0], truth=pack(x2))]


def test_all448_native_assignments_and_every_ambiguous_zero():
    root = lambda r: r*(r-1)//2; zeros = 0
    for S, w1, w2 in product(range(7), range(2), range(2)):
        expected = set(scalar_zeros(S, w1, w2)); actual = set()
        for u, v, z1, z2 in product(range(2), repeat=4):
            E = root(S-2*u-3*v)+root(u+v+w1-2*z1)+root(u+v+w2-2*z2)
            assert E >= 0
            if E == 0:
                actual.add((u, v, z1, z2)); zeros += 1
                assert u ^ v ^ z1 ^ z2 == int(2 <= S <= 4)*(1 ^ w1 ^ w2)
        assert actual == expected
    assert zeros == 32
    rows = list(product(range(4), repeat=2))
    D = parity_mask(*(pack(row[j] >> b & 1 for row in rows) for j in range(2) for b in range(2)), 65535)
    assert D == pack(2 <= a+b <= 4 for a, b in rows)


def test_projected_minor_completions_match_every_small_affine_space():
    rng = random.Random(2164)
    for _ in range(40):
        equations = [(rng.randrange(256), rng.randrange(2)) for j in range(5)]
        space = linear_space(equations, 8)
        if space['status'] != 'exact_GF2_affine_space':
            continue
        mapping = minor_projection(space, 4)
        for minor in range(16):
            expected = {w for w in range(256) if w & 15 == minor and all(
                ((mask & w).bit_count() & 1) == rhs for mask, rhs in equations)}
            assert set(completions(mapping, minor)) == expected


def test_pair_fit_keeps_noninteger_affine_virtual_parity_and_both_real_heights():
    ctx, D, anchor, wires = fixture(); bank = prepare_pairs(ctx, wires, anchor)
    wm = minor_word(ctx, wires[0]['truth'] ^ wires[1]['truth'] ^ anchor)
    bank['seeds'] = {wm: bank['seeds'][wm]}
    heights = ctx['problem']['C'] @ np.asarray([wm >> j & 1 for j in range(ctx['d'])])
    assert np.any((heights != 0) & (heights != 1))
    space = screen(ctx, D, anchor)
    assert space['status'] == 'exact_GF2_affine_space'
    result = fit_pairs(ctx, D, bank, space, seconds=2)
    assert result['status'] == 'exact_known_readout_pair_found'
    assert len(result['witness']['selected']) == 5
    assert result['witness']['all_individual_integer_Boolean_heights_verified']
    bad = [dict(wires[0], truth=wires[0]['truth'] ^ 1)]
    with pytest.raises(ValueError, match='packed'):
        prepare_pairs(ctx, bad, anchor)


def test_even_center_geometry_matches_all_small_virtual_parity_words():
    ctx, _, anchor, _ = fixture(); rng = random.Random(2164)
    for _ in range(8):
        D = rng.randrange(1 << 16); G = D ^ (D & anchor)
        space = screen(ctx, D, anchor); expected = set(); p = ctx['problem']
        for word in range(1 << (ctx['d']+ctx['k'])):
            minor = word & ((1 << ctx['d'])-1)
            if ((minor & ctx['center_row']).bit_count() & 1) != 1:
                continue
            W = np.asarray([(row & minor).bit_count() & 1 for row in ctx['rows']])
            output = np.asarray([(G >> r & 1) ^ ((D >> r & 1)*int(w)) for r, w in enumerate(W)])
            target = ctx['old'] @ np.asarray([word >> (ctx['d']+j) & 1 for j in range(ctx['k'])]) % 2
            phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
            if not np.any(target ^ output ^ (p['A'] @ phase % 2)):
                expected.add(word)
        if space['status'] == 'exact_no_productive_old_subset_in_prefix':
            assert not any((w >> ctx['d']).bit_count() >= 5 for w in expected)
        elif space['status'] == 'exact_GF2_contradiction':
            assert not expected
        else:
            actual = {space['particular']}
            for v in space['nullspace']:
                actual |= {w ^ v for w in tuple(actual)}
            assert actual == expected


def test_parallel_block_builder_has_four_honestly_counted_outputs():
    program = blocks(1, [0, 3], [[0, 1], [1, -1]], [[0, 2]])
    assert program == [dict(form=[0, 3], weights=[2, 3]), dict(form=[0, 1, 1, 1], weights=[2]),
        dict(form=[1, -1, 1, 1, 0], weights=[2]), dict(form=[0, 2, 0, 0, 0, 0], weights=[2])]
