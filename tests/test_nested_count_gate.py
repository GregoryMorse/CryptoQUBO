import numpy as np
from compiler.current_care_technology import pack
from compiler.nested_count_gate import search


def data():
    B = np.asarray([[w >> i & 1 for i in range(12)] for w in range(1 << 12)], dtype=np.int64)
    forms = [[0]+[int(i//3 == j) for i in range(12)] for j in range(4)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    highs = [(A @ f)//2 for f in forms]
    return B, forms, highs


def test_majority_of_new_count_states_plus_one_corrective_state_is_found():
    B, forms, (a, b, c, d) = data()
    H = (a*b ^ a*c ^ b*c) ^ d ^ B[:, 0]
    r = search(B, pack(H), forms, maximum_counts=4, seconds=4)
    assert r['point'] is not None and r['complete_iterator']
    assert r['point']['physical_output_cost'] <= 5
    assert r['point']['gate']['kind'] == 'MAJ'


def test_and_of_new_counts_plus_two_corrective_counts_is_included():
    B, forms, (a, b, c, d) = data()
    r = search(B, pack((a*b) ^ c ^ d), forms, maximum_counts=4, seconds=4)
    assert r['point'] is not None
    assert r['point']['gate']['kind'] == 'AND'
    assert r['point']['physical_output_cost'] == 5
    assert r['physical_helpers_are_fully_charged']


def test_decoder_masks_and_all_integer_root_states_replay_independently():
    B, forms, (a, b, c, d) = data()
    target = pack((a*b ^ a*c ^ b*c) ^ d ^ B[:, 0])
    p = search(B, target, forms, maximum_counts=4, seconds=4)['point']
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    counts = [A @ f for f in p['count_forms']]
    highs = [v//2 for v in counts]
    inputs = [highs[j] for j in p['gate']['count_inputs']]
    gate_sum = sum(inputs, np.zeros(len(B), dtype=np.int64))
    output = gate_sum//2
    for S, u in zip(counts, highs):
        assert np.all(np.isin(S-2*u, (0, 1)))
    assert np.all(np.isin(gate_sum-2*output, (0, 1)))
    for active, u in zip(p['count_output_mask'], highs):
        if active:
            output ^= u
    output ^= (A @ p['phase']) & 1
    assert pack(output) == target


def test_no_match_is_scoped_to_the_completed_declared_circuit_family():
    B, forms, _ = data()
    r = search(B, pack(np.prod(B, axis=1)), forms, maximum_counts=4, seconds=4)
    assert r['complete_iterator'] and r['point'] is None
    assert r['gates_tested'] == {'AND': 6, 'MAJ': 4}
