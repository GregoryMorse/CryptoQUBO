from itertools import combinations
import time
from scripts.search_order_two_four_cells import linear_fingerprints, four_xor_mitm


def brute(values, target):
    return next((indices for indices in combinations(range(len(values)), 4)
                 if values[indices[0]] ^ values[indices[1]]
                 ^ values[indices[2]] ^ values[indices[3]] == target), None)


def test_fingerprint_is_linear_not_a_cryptographic_hash():
    images, target = linear_fingerprints([0b1101, 0b1011], 0b0110)
    assert images[0] ^ images[1] == target


def test_deliberate_total_hash_collision_does_not_lose_a_witness():
    values = [1, 2, 4, 8, 16, 32, 64]
    target = 1 ^ 8 ^ 32 ^ 64
    result = four_xor_mitm(values, target, fingerprint_bits=0, block_size=3)
    assert result['winner'] is not None
    assert result['false_fingerprint_matches'] > 0
    assert len(set(result['winner'])) == 4
    assert sum(values[i] for i in result['winner']) == target


def test_all_colliding_groups_are_replayed_for_an_exact_negative():
    values = [1, 2, 4, 8, 16, 32, 64]
    for target in (0, 7, 15, 83, 120, 127):
        for hash_bits in (0, 1, 128):
            result = four_xor_mitm(values, target, fingerprint_bits=hash_bits,
                                   block_size=4)
            assert (result['winner'] is None) == (brute(values, target) is None)
            assert result['exhausted'] == (result['winner'] is None)
            if result['exhausted']:
                assert result['query_pairs_processed'] == 21


def test_timeout_is_neither_an_exhausted_dictionary_nor_infeasibility():
    result = four_xor_mitm([1, 2, 4, 8], 15, deadline=time.monotonic()-1)
    assert not result['exhausted']
    assert result['winner'] is None
    assert 'timeout' in result['phase']
