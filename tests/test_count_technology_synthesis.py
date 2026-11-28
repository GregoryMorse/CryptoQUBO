import numpy as np
from compiler.current_care_technology import pack
from compiler.optimal_count_gate import search


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def decode(B, point):
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    states = [(A @ f)//2 for f in point['count_forms']]
    ports = [states[p['index']] if p['kind'] == 'count_state' else A @ p['form']
             for p in point['technology_inputs']]
    ports += [np.zeros(len(B), dtype=np.int64)]*(3-len(ports))
    cell = point['technology_cell']
    for gate in cell['gates']:
        values = [ports[i] ^ flip for i, flip in zip(gate['inputs'], gate['phases'])]
        ports.append((sum(values, np.zeros(len(B), dtype=np.int64))//2) ^ gate['output_phase'])
    value = (A @ point['phase']) & 1
    for flag, state in zip(point['count_output_mask'], states):
        if flag:
            value ^= state
    for flag, state in zip(cell['decoder_output_mask'], ports[3:]):
        if flag:
            value ^= state
    assert point['physical_output_cost'] == len(states)+cell['physical_state_cost']
    return value


def test_two_edge_cell_on_new_counts_beats_single_gate_alphabet():
    B = cube(8)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(4)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    a, b, c, d = [(A @ f)//2 for f in forms]
    H = (a&b)^(a&c)^d^B[:, 0]
    result = search(B, pack(H), forms, seconds=5, all_three_input_cells=True)
    assert result['complete_iterator'] and result['point']['physical_output_cost'] == 6
    assert result['point']['technology_cell']['physical_state_cost'] == 2
    assert np.array_equal(decode(B, result['point']), H)


def test_cubic_cell_with_inactive_internal_state_replays_every_parent_row():
    B = cube(8)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(4)]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    a, b, c, d = [(A @ f)//2 for f in forms]
    H = (a&b&c)^d^B[:, 2]
    result = search(B, pack(H), forms, seconds=5, all_three_input_cells=True)
    assert result['point']['physical_output_cost'] == 6
    assert result['point']['technology_cell']['maxQ'] <= 2
    assert np.array_equal(decode(B, result['point']), H)


def test_all_256_free_input_functions_synthesize_with_at_most_two_states():
    B = cube(3)
    forms = [[0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]]
    for truth in range(256):
        H = np.asarray([truth >> i & 1 for i in range(8)])
        result = search(B, pack(H), forms, seconds=3, all_three_input_cells=True)
        assert result['point'] is not None and result['point']['physical_output_cost'] <= 2
        assert np.array_equal(decode(B, result['point']), H)


def test_linear_count_baseline_has_no_spurious_technology_states():
    B = cube(6)
    forms = [[0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1], [0, 2, 0, 0, 0, 0, 0]]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    H = ((A @ forms[0])//2) ^ ((A @ forms[1])//2) ^ B[:, 0]
    result = search(B, pack(H), forms, seconds=5, all_three_input_cells=True)
    assert result['point']['physical_output_cost'] == 2
    assert result['point']['technology_cell']['physical_state_cost'] == 0
    assert np.array_equal(decode(B, result['point']), H)
