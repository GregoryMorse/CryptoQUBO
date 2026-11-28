from itertools import product
import random
import numpy as np
from compiler.integer_count_range import prepare
from compiler.weighted_count_wire_completion import completion_context
from compiler.gated_affine_readout import geometry, witness, fit
from compiler.cascaded_counter_cells import gate_specs, gate_output, gated_profiles


def packed(values):
    return sum(int(v) << i for i, v in enumerate(values))


def fixture():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    x, y, z = B.T
    old = np.column_stack((x*y, x*z, y*z, x*y*z))
    return completion_context(prepare(B), old)


def test_packed_gate_geometry_matches_all_small_minor_words():
    rng = random.Random(2156); ctx = fixture(); p = ctx['problem']
    for _ in range(30):
        G, D = rng.randrange(256), rng.randrange(256)
        result = geometry(ctx, G, D)
        actual = set()
        if result['status'] == 'exact_GF2_affine_space':
            actual = {result['particular']}
            for v in result['nullspace']:
                actual |= {w ^ v for w in tuple(actual)}
        expected = set()
        for word in range(256):
            minor = np.asarray([word >> j & 1 for j in range(4)], dtype=np.int64)
            f = p['numerator'] @ minor
            if (2*f[0]+sum(f[1:])) % 2 != 1:
                continue
            values = p['C'] @ minor % 2
            output = np.asarray([(G >> i & 1) ^ ((D >> i & 1)*int(v)) for i, v in enumerate(values)])
            target = ctx['old'] @ np.asarray([word >> (4+j) & 1 for j in range(4)]) % 2
            phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
            if not np.any(output ^ target ^ (p['A'] @ phase % 2)):
                expected.add(word)
        if result['status'] == 'exact_no_productive_old_subset_in_prefix':
            assert not any((w >> 4).bit_count() >= 4 for w in expected)
        else:
            assert actual == expected


def test_integer_height_fitter_recovers_a_known_affine_readout():
    ctx = fixture(); x = ctx['problem']['A'][:, 1]
    target = ctx['old'].sum(axis=1) % 2
    G, D = packed(target ^ x), 255
    space = geometry(ctx, G, D)
    assert space['status'] == 'exact_GF2_affine_space'
    result = fit(ctx, G, D, space, seconds=2)
    assert result['status'] == 'exact_full_care_gated_Boolean_readout_found'
    assert witness(ctx, G, D, result['completion_word']) == result['witness']


def test_four_profiles_cover_every_nonconstant_wire_gate_polarity():
    u, v, w, mask = 0b10101010, 0b11001100, 0b11110000, 255
    parent_phase = (0, mask, w, w ^ mask)
    for kind, phase in gate_specs():
        if kind == 'and_uv':
            continue
        truth = u ^ v ^ gate_output(u, v, w, kind, phase, mask)
        assert any(kind == k and any(truth == G ^ (D & (w ^ flip)) ^ p
            for flip in (0, mask) for p in parent_phase)
            for k, _phase, G, D in gated_profiles(u, v, mask))
