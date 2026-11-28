from itertools import product
import numpy as np
from compiler.count_prefix_cell_cover import prepare, search_prefix
from compiler.current_care_technology import pack
from compiler.bulk_free_readout_cells import truth_for


def native(target):
    B = np.asarray(list(product((0, 1), repeat=4)), dtype=np.int64)
    forms = [[0, 1, 1, 1, 0], [0, 1, 1, 0, 0]]
    wires = [[0]+[int(i == j) for j in range(4)] for i in range(4)]
    return B, prepare(B, pack(target(B)), forms, wires), forms


def test_real_nonlinear_prefix_saves_a_cubic_cell_and_is_charged():
    B, bank, forms = native(lambda B: ((B[:, :3].sum(axis=1)//2)*B[:, 3]))
    result = search_prefix(bank, forms[0], maximum_outputs=2)
    best = result['best']
    assert result['complete_iterator']
    assert best['physical_output_cost'] == 2
    assert best['prefix_physical_output_cost'] == 1
    h = pack(B[:, :3].sum(axis=1)//2); low = pack(B[:, :3].sum(axis=1) & 1)
    output = h if best['prefix_carry_coefficient'] else 0
    for cell in best['cells']:
        output ^= truth_for(cell, [*bank['wires'], h, low])
    for i in best['count_indices']:
        output ^= bank['count_columns'][i]
    for coefficient, column in zip(best['phase'], bank['physical']):
        if coefficient:
            output ^= column
    assert output == bank['carry']


def test_this_one_prefix_parallel_new_cells_cannot_create_degree_four():
    B, bank, forms = native(lambda B: np.prod(B, axis=1))
    result = search_prefix(bank, forms[0])
    assert result['complete_iterator']
    assert result['best'] is None


def test_residual_low_bit_is_an_actual_reusable_prefix_readout():
    B, bank, forms = native(lambda B: np.prod(B[:, :3], axis=1))
    result = search_prefix(bank, forms[0], maximum_outputs=2)
    assert result['complete_iterator']
    assert result['best']['physical_output_cost'] == 2


def test_old_only_gate_can_be_combined_with_a_prefix_gate():
    B = np.asarray(list(product((0, 1), repeat=6)), dtype=np.int64)
    forms = [[0, 1, 1, 1, 0, 0, 0], [0, 1, 1, 0, 0, 0, 0]]
    wires = [[0]+[int(i == j) for j in range(6)] for i in range(6)]
    target = ((B[:, :3].sum(axis=1)//2)*B[:, 3]) ^ (B[:, 4]*B[:, 5])
    bank = prepare(B, pack(target), forms, wires)
    restricted = search_prefix(bank, forms[0], maximum_outputs=3, include_old_new=False)
    expanded = search_prefix(bank, forms[0], maximum_outputs=3)
    assert restricted['complete_iterator']
    assert restricted['best'] is None
    assert expanded['complete_iterator']
    assert expanded['old_new_pair_iterator_complete']
    assert expanded['best']['physical_output_cost'] == 3
    assert expanded['best']['all_intermediate_outputs_charged']
