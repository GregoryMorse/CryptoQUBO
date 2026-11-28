from copy import deepcopy
from itertools import combinations
import numpy as np
import pytest
from compiler.count_block_triples import rejected_triples, search, replay
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_tensor_rejections_match_literal_group_xors():
    rng = np.random.default_rng(2268)
    C = rng.integers(0, 4, size=(12, 8))
    for rows in ([0, 1, 2, 3], [0, 1, 4, 5, 8, 9], list(range(12))):
        table = rejected_triples(C, rows)
        for i, j, k in combinations(range(8), 3):
            parity = 0
            for row in rows:
                parity ^= 1 << int(C[row, i]+4*C[row, j]+16*C[row, k])
            assert table[i, j, k] == (parity == 0)
    structured = np.asarray([[0, 0, 2, 0, 0, 0], [0, 0, 2, 1, 1, 0],
                             [0, 1, 3, 0, 1, 0], [0, 1, 3, 1, 0, 1]])
    table = rejected_triples(structured, [0, 1, 2, 3])
    assert table[0, 1, 2]
    assert not table[0, 1, 3] and not table[0, 1, 5]


def test_arbitrary_three_count_relation_recovers_a_full_care_point():
    B = cube(9)
    forms = [[0]+[int(i//3 == j) for i in range(9)] for j in range(3)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    a, b, c = (A @ f for f in forms)
    H = (((a == 3) & (b >= 2)).astype(np.int64) ^ (c >= 2).astype(np.int64) ^ B[:, 0])
    result = search(B, pack(H), forms, seconds=4)
    assert result['point'] is not None
    p = result['point']
    keys = sum((4**j * (A @ f) for j, f in enumerate(p['count_forms'])), np.zeros(len(B), dtype=np.int64))
    values = np.asarray([p['table'][str(int(k))] for k in keys]) ^ ((A @ p['phase']) & 1)
    assert np.array_equal(values, H)


def negative():
    B = cube(12)
    forms = [[0]+[int(i//3 == j) for i in range(12)] for j in range(3)]
    target = pack(np.prod(B, axis=1))
    result = search(B, target, forms, seconds=4)
    assert result['complete_iterator'] and result['point'] is None
    return B, target, result


def test_negative_family_has_independent_literal_xor_coverage():
    B, target, result = negative()
    assert replay(B, target, result)['covered_distinct_count_triples'] == 1


def test_tampered_three_count_certificate_does_not_replay():
    B, target, result = negative()
    bad = deepcopy(result)
    bad['cuts'][0]['removed_triple_flat_indices'].clear()
    with pytest.raises(ValueError, match='incomplete'):
        replay(B, target, bad)
