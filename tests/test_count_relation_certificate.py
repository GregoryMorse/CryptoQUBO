from copy import deepcopy
import numpy as np
import pytest
from compiler.count_relation_ports import search, cut_pairs
from compiler.count_relation_certificate import rejected_pairs, replay
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_independent_matrix_moment_cuts_equal_literal_signature_quadrants():
    B = cube(5)
    counts = 4*(B[:, :3].sum(axis=1))+B[:, 3:].sum(axis=1)
    for rows in ([0, 1, 4, 5], [0, 1, 6, 9, 14, 15], list(range(16))):
        assert np.array_equal(rejected_pairs(B, counts, rows), ~cut_pairs(B, counts, rows))


def fixture(blocks=1):
    B = cube(9 if blocks == 2 else 6)
    H = np.prod(B, axis=1)
    forms = [[0]+[int(i < 3) for i in range(B.shape[1])]]
    if blocks == 2:
        forms.append([0]+[int(3 <= i < 6) for i in range(B.shape[1])])
    wires = [[0]+[int(i == j) for j in range(B.shape[1])] for i in range(B.shape[1])]
    result = search(B, pack(H), forms, wires, seconds=4, count_blocks=blocks)
    assert result['complete_iterator'] and not result['positives']
    return B, pack(H), result


def test_complete_one_and_two_count_family_coverage_replays_independently():
    for blocks in (1, 2):
        B, target, result = fixture(blocks)
        checked = replay(B, target, result)
        assert checked['every_declared_combination_covered'] and checked['count_blocks'] == blocks


def test_tampered_rows_or_batch_counts_do_not_pass_replay():
    B, target, result = fixture()
    bad = deepcopy(result)
    bad['records'][0]['cuts'][0]['rows'] = [0]
    with pytest.raises(ValueError, match='annihilate'):
        replay(B, target, bad)
    bad = deepcopy(result)
    bad['records'][0]['cuts'][0]['removed_pairs'] += 1
    with pytest.raises(ValueError, match='batch removal'):
        replay(B, target, bad)


def test_missing_count_jobs_or_false_completion_are_rejected():
    B, target, result = fixture(2)
    bad = deepcopy(result)
    bad['records'].pop()
    with pytest.raises(ValueError, match='omits'):
        replay(B, target, bad)
