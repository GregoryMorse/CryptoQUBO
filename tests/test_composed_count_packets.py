import numpy as np
from compiler.composed_count_packets import add_planes, admit_count, search
from compiler.current_care_technology import pack
from compiler.integer_count_range import prepare
from compiler.three_output_count_projection import parity


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_bit_sliced_addition_matches_every_bounded_scalar_input():
    pairs = [(a, b) for a in range(16) for b in range(16-a)]
    x = [pack([a >> j & 1 for a, b in pairs]) for j in range(4)]
    y = [pack([b >> j & 1 for a, b in pairs]) for j in range(4)]
    result = add_planes(x, y)
    for row, (a, b) in enumerate(pairs):
        assert sum((col >> row & 1) << j for j, col in enumerate(result)) == a+b


def test_admission_reuses_only_integer_affine_boolean_digits():
    B = cube(4)
    p = prepare(B)
    f = [0, 1, 2, 4, 8]
    S = p['A'] @ f
    point = admit_count(B, pack(parity(S)), f, p)
    assert point['physical_output_cost'] == 0
    assert len(point['reused_integer_affine_digits']) == 3
    assert np.array_equal((p['A'] @ point['phase']) & 1, parity(S))
    assert np.all(np.isin(p['A'] @ point['count_form'], (0, 1)))


def test_pair_recipe_finds_nonlinear_count_with_no_optimization_solver():
    B = cube(6)
    p = prepare(B)
    f = [0, 1, 1, 1, 0, 0, 0]
    g = [0, 0, 0, 0, 1, 1, 1]
    S = p['A'] @ (np.asarray(f)+2*np.asarray(g)) + 3
    H = parity(S) ^ B[:, 0] ^ B[:, 5]
    result = search(B, pack(H), [f, g], p, seconds=3)
    assert result['point'] is not None and result['solver_calls'] == 0
    point = result['point']
    source = p['A'] @ point['original_count_form']
    expected = (p['A'] @ point['phase']) & 1
    for weight in point['weights']:
        expected ^= (source >> (weight.bit_length()-1)) & 1
    assert np.array_equal(expected, H)


def test_three_distinct_count_mass5_recipe_is_included_and_replayed():
    B = cube(9)
    p = prepare(B)
    forms = [[0]+[int(i//3 == j) for i in range(9)] for j in range(3)]
    S = p['A'] @ (np.asarray(forms[0])+2*np.asarray(forms[1])+2*np.asarray(forms[2]))
    H = parity(S) ^ B[:, 0]
    result = search(B, pack(H), forms, p, seconds=4)
    assert result['point'] is not None
    assert result['point']['recipe']['stage'] == 'three_counts_mass5'
    assert result['point']['physical_output_cost'] <= 3


def test_masked_high_output_retains_and_charges_inactive_count_digits():
    B = cube(6)
    p = prepare(B)
    form = [3, 1, 1, 1, 2, 2, 2]
    S = p['A'] @ form
    H = (S >> 3) & 1
    point = admit_count(B, pack(H), form, p, signal_mask=4)
    assert point is not None
    assert point['physical_output_cost'] == 3
    assert point['output_mask'] == [0, 0, 1]
    assert point['circuit_intermediate_outputs'] == 2
    expected = (p['A'] @ point['phase']) & 1
    for w, active in zip(point['weights'], point['output_mask']):
        if active:
            expected ^= (S >> (w.bit_length()-1)) & 1
    assert np.array_equal(expected, H)


def test_masked_pair_scan_does_not_require_all_outputs_in_the_decoder():
    B = cube(6)
    p = prepare(B)
    forms = [[0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1]]
    S = p['A'] @ (np.asarray(forms[0])+2*np.asarray(forms[1])) + 3
    H = ((S >> 1) ^ (S >> 3)) & 1
    result = search(B, pack(H), forms, p, seconds=3, signal_masks=(5,))
    assert result['point'] is not None
    assert result['point']['original_signal_mask'] == 5
    assert result['point']['circuit_intermediate_outputs'] >= 1
