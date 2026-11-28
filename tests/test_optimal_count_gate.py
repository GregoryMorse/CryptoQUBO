import numpy as np
from compiler.current_care_technology import pack
from compiler.optimal_count_gate import search


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_three_corrective_counts_complete_the_six_state_and_circuit():
    B = cube(10)
    forms = [[0]+[int(i//2 == j) for i in range(10)] for j in range(5)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    a, b, c, d, e = [(A @ f)//2 for f in forms]
    H = (a&b)^c^d^e
    result = search(B, pack(H), forms, seconds=4)
    assert result['complete_iterator']
    assert result['point']['physical_output_cost'] == 6
    assert result['point']['gate']['kind'] == 'AND'
    assert result['all_corrective_count_cardinalities_included']


def test_old_integer_boolean_gate_input_costs_no_new_state():
    B = cube(3)
    forms = [[0, 1, 1, 0], [0, 0, 0, 2], [0, 1, 0, 1]]
    H = np.prod(B, axis=1)
    result = search(B, pack(H), forms, seconds=4)
    assert result['complete_iterator'] and result['point']['physical_output_cost'] == 2
    assert any(p['kind'] == 'old_integer_Boolean' for p in result['point']['gate']['inputs'])


def test_rank_zero_count_space_is_supported_without_fictitious_state_cost():
    B = cube(3)
    forms = [[0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]]
    result = search(B, pack(B[:, 0]&B[:, 1]), forms, seconds=4)
    assert result['count_syndrome_rank'] == 0
    assert result['point']['physical_output_cost'] == 1
    assert not result['point']['count_forms']


def test_full_care_zero_graph_and_decoder_masks_replay():
    B = cube(10)
    forms = [[0]+[int(i//2 == j) for i in range(10)] for j in range(5)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    a, b, c, d, e = [(A @ f)//2 for f in forms]
    H = (a&b)^c^d^e^B[:, 0]
    point = search(B, pack(H), forms, seconds=4)['point']
    states = [(A @ f)//2 for f in point['count_forms']]
    inputs = [states[p['index']] if p['kind'] == 'count_state' else A @ p['form'] for p in point['gate']['inputs']]
    output = sum(inputs, np.zeros(len(B), dtype=np.int64))//2
    for active, state in zip(point['count_output_mask'], states):
        if active:
            output ^= state
    output ^= (A @ point['phase']) & 1
    assert np.array_equal(output, H)
