from itertools import product

import numpy as np

from compiler.four_bit_tangent_module import selected_low_orbit_qubo, selected_low_orbit_words
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.probe_four_bit_dyadic_orbit import verify_selected_orbit
from scripts.probe_selected_low_orbit import find_xor_quartet, find_xor_triple, screen_top_plane


def test_selected_low_orbit_is_a_four_port_maxq1_gadget():
    for complement in (False, True):
        q = selected_low_orbit_qubo(complement=complement)
        assert max(map(abs, q)) == 1
        offset, h, j = _zero_auxiliary_terms(q, 4)
        assert all(2*bias + sum(c for edge, c in j.items() if i in edge) == 0
                   for i, bias in enumerate(h))
        for a, b in product((0, 1), repeat=2):
            chi = a ^ b ^ complement
            for u, v in product((0, 1), repeat=2):
                bits = (a, b, u, v)
                energy = offset + sum(c*s for c, s in zip(h, bits)) + sum(
                    c*bits[i]*bits[k] for (i, k), c in j.items())
                assert energy == ((v if chi else u) != a)
            words = list(selected_low_orbit_words(a, b, complement=complement))
            phases = []
            for w in words:
                u, v = w & 1, w >> 1 & 1
                t = u + v + 2*(w >> 2)
                assert (v if chi else u) == a
                assert (u-a-chi*t) % 2 == 0
                phases.append(t % 16)
            assert phases == list(range(16))


def test_affine_orbit_decodes_every_unit_pair_on_native_control():
    m = 32
    left = np.arange(1, m, 2, dtype=np.int64)
    right = np.asarray([pow(int(x), -1, m) for x in left], dtype=np.int64)
    columns = np.column_stack((left >> 1 & 1, 1 - (left >> 2 & 1)))
    result = verify_selected_orbit(m, left, right, columns, dict(axes=(0, 1), complement=True))
    assert result == dict(unit_pairs=256, high_orbit_bits=5, extra_orbit_bits=1)


def test_projected_count_dual_detects_missing_cubic():
    # An independent direction survives reduction in the nonmember case.
    def directions(pair):
        return pair, 0

    out = screen_top_plane((0b1010, 0b1100), directions, 0b0001)
    assert not out['module_member']
    assert out['dual_row_indices'] == [0]
    control = screen_top_plane((0b1010, 0b1100), directions, 0b1000)
    assert control['module_member']
    assert control['bounded_match'] == [(0, 1, 1, 0)]


def test_triple_join_checks_full_words_and_detects_a_completed_negative():
    bank = {1: 1, 2: 2, 4: 4, 8: 8, 1 << 75: 1 << 75}
    match, _ = find_xor_triple(bank, 3 ^ (1 << 75), 1)
    assert set(match) == {1, 2, 1 << 75}
    assert find_xor_triple(bank, 15, 1) == (None, True)


def test_quartet_bucket_join_with_wide_words_and_no_shortcuts():
    bank = {1: 1, 2: 2, 4: 4, 8: 8, 16: 16, 1 << 75: 1 << 75}
    match, report = find_xor_quartet(bank, 19 ^ (1 << 75), 1, bucket_bits=1)
    assert set(match) == {1, 2, 16, 1 << 75}
    assert report['stop'] == 'exact_match'
    match, report = find_xor_quartet(bank, 31, 1, bucket_bits=2)
    assert match is None and report['complete']
    assert report['pair_sums_processed'] == report['total_pair_sums'] == 15
