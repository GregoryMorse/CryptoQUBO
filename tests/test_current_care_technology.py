from itertools import product
import numpy as np
from compiler.current_care_technology import search, seven_planes, counter_planes, pack


def physical_forms(n):
    return [[0]+[int(i == j) for j in range(n)] for i in range(n)]


def test_targeted_rank_two_completion_can_use_inputs_outside_the_given_bank():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64); a, b, c = B.T
    result = search(B, pack((a*b) ^ (a*c) ^ (b*c)), physical_forms(3)[:1], seconds=3, maximum_outputs=1)
    assert result['witness'] is not None and result['witness']['physical_output_cost'] == 1
    assert result['witness']['genuine_auxiliary_outputs'] == 0
    assert result['anchor_attempts'][-1]['all_individual_integer_Boolean_heights_verified']


def test_counter_seven_has_a_real_charged_high_helper_when_not_affine():
    B = np.asarray(list(product(range(2), repeat=7)), dtype=np.int64); S = B.sum(axis=1)
    middle, high = seven_planes(list(map(pack, B.T)))
    assert middle == pack(S//2 % 2) and high == pack(S//4)
    result = search(B, pack(S//2 % 2), physical_forms(7), seconds=4, maximum_outputs=2)
    found = result['witness']; assert found is not None
    assert found['physical_output_cost'] == 2 and found['genuine_auxiliary_outputs'] == 1
    assert found['blocks'][0]['decoder_mask'] == [1, 0]
    for row in B:
        S = int(sum(row)); zeros = []
        for u, v in product(range(2), repeat=2):
            r = S-2*u-4*v; E = r*(r-1)//2
            assert E >= 0
            if not E:
                zeros.append((u, v)); assert u == (S//2 % 2)
        assert len(zeros) == 1


def test_counter_high_bit_reuse_must_be_a_verified_integer_affine_readout():
    low = np.asarray(list(product(range(2), repeat=7)), dtype=np.int64); S = low.sum(axis=1)
    B = np.column_stack((low, S//4))
    result = search(B, pack(S//2 % 2), physical_forms(8), seconds=4, maximum_outputs=1)
    found = result['witness']; assert found is not None
    assert found['physical_output_cost'] == 1 and found['genuine_auxiliary_outputs'] == 0
    block = found['blocks'][0]; assert block['kind'] == 'counter7_free_high'
    values = np.column_stack((np.ones(len(B), dtype=np.int64), B)) @ np.asarray(block['form'])
    assert np.all((values >= 0) & (values <= 3))


def test_rank_neutral_moves_are_necessary_for_a_real_three_MAJ_circuit():
    # Three MAJ(x_i,d,e) have seven quadratic edges but polar rank TWO.
    # Strict rank descent would demand a single MAJ/AND,which is impossible
    # for these physical input roots. Two rank-neutral moves make progress.
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    a, b, c, d, e = B.T
    maj = lambda x: (x*d) ^ (x*e) ^ (d*e)
    carry = pack(maj(a) ^ maj(b) ^ maj(c))
    old = search(B, carry, physical_forms(5), seconds=2, maximum_outputs=3, allow_rank_neutral=False)
    assert old['witness'] is None
    new = search(B, carry, physical_forms(5), seconds=4, maximum_outputs=3)
    assert new['witness'] is not None and new['witness']['physical_output_cost'] == 3
    assert new['rank_neutral_moves'] >= 2 and {r['rank'] for r in new['trace']} == {2, 0}
    assert any(layer['outputs'] == 1 and layer['first_cell_groups'] >= 2 for layer in new['beam_layers'])


def test_five_input_counter_charges_helper_and_removes_rank_four():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64); S = B.sum(axis=1)
    assert counter_planes(list(map(pack, B.T))) == (pack(S//2 % 2), pack(S//4))
    result = search(B, pack(S//2 % 2), physical_forms(5), seconds=4, maximum_outputs=2)
    found = result['witness']; assert found is not None
    assert found['physical_output_cost'] == 2 and found['genuine_auxiliary_outputs'] == 1
    assert found['blocks'][0]['kind'] == 'counter5_GENUINE_high_helper'


def test_five_input_counter_reuses_a_genuinely_free_high_bit():
    low = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64); S = low.sum(axis=1)
    B = np.column_stack((low, S//4))
    result = search(B, pack(S//2 % 2), physical_forms(6), seconds=4, maximum_outputs=1)
    found = result['witness']; assert found is not None
    assert found['physical_output_cost'] == 1 and found['genuine_auxiliary_outputs'] == 0
    assert found['blocks'][0]['kind'] == 'counter5_free_high'


def test_antipodal_counter_shortcut_does_not_exclude_constant_input_case():
    B = np.asarray([r for r in product(range(2), repeat=4) if 0 < sum(r) < 4], dtype=np.int64)
    carry = pack(B.sum(axis=1)//2)
    found = search(B, carry, [*physical_forms(4), [0]*5], seconds=3, maximum_outputs=1)
    assert found['antipodal_care'] and found['witness'] is not None
    assert found['witness']['physical_output_cost'] == 1
    assert found['witness']['blocks'][0]['kind'] == 'counter5_free_high'


def test_general_even_count_flattening_outperforms_every_high_bit_polarity():
    from compiler.integer_count_range import prepare
    # Antipodal30-point care: T=sum(x)-2*x0 lies0..3. No literal polarity
    # has a free affine high bit,yet this ONE-output count is available.
    B = np.asarray([r for r in product(range(2), repeat=5)
                    if 0 <= sum(r)-2*r[0] <= 3], dtype=np.int64)
    S = B.sum(axis=1); A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    problem = prepare(B); D = problem['denominator']
    for polarity in range(32):
        count = sum((1-B[:, j]) if polarity >> j & 1 else B[:, j] for j in range(5))
        high = count//4; numerator = problem['numerator'] @ high[problem['minor_rows']]
        assert np.any(numerator % D) or not np.array_equal(A @ (numerator//D), high)
    carry = pack(S//2 % 2)
    old = search(B, carry, physical_forms(5), seconds=3, maximum_outputs=1,
                 allow_counter_flattening=False)
    assert old['witness'] is None
    new = search(B, carry, physical_forms(5), seconds=3, maximum_outputs=1)
    assert new['counter_high_free'] == 0 and new['counter_count_flattening_hits'] >= 1
    assert new['witness']['physical_output_cost'] == 1
    assert new['witness']['genuine_auxiliary_outputs'] == 0
    block = new['witness']['blocks'][0]
    assert block['kind'] == 'counter5_flattened_count'
    T = A @ np.asarray(block['form'])
    assert np.all((T >= 0) & (T <= 3))
    for value in T:
        zeros = []
        for output in (0, 1):
            residual = int(value)-2*output; energy = residual*(residual-1)//2
            assert energy >= 0
            if energy == 0:
                zeros.append(output)
        assert zeros == [int(value)//2]


def test_recovered_count_seeds_are_replayed_and_can_skip_the_range_solve():
    import pytest
    B = np.asarray([r for r in product(range(2), repeat=5)
                    if 0 <= sum(r)-2*r[0] <= 3], dtype=np.int64)
    carry = pack(B.sum(axis=1)//2 % 2)
    result = search(B, carry, physical_forms(5), seconds=3, maximum_outputs=1,
                    count_form_seeds=[[0, -1, 1, 1, 1, 1]])
    assert result['independently_replayed_count_form_seeds'] == 1
    assert result['counter_count_flattening_tests'] == 0
    assert result['witness']['physical_output_cost'] == 1
    with pytest.raises(ValueError, match='count seed failed full-source'):
        search(B, carry, physical_forms(5), seconds=3, maximum_outputs=1,
               count_form_seeds=[[0, 5, 0, 0, 0, 0]])
