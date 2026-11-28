import itertools
import numpy as np
import pytest
from compiler.count_bank_coefficient_selection import prepare, replay
from compiler.general_count_dyadic_lift import construct
from compiler.certified_cell_program import FORMAT
from compiler.affine_count_circuit import root_coefficients, expression
from compiler.current_care_technology import pack
from sat_qubo.shared_inverse_leaf import metrics


def fixture():
    B = np.asarray([[w >> i & 1 for i in range(4)] for w in range(16)], dtype=np.int64)
    forms = [[0, 1, 1, 0, 0], [0, 0, 0, 1, 1], [0, 1, 0, 1, 0]]
    parent = dict(modulus=4, target=1, variables=4, auxiliary_bits=0, coefficients=[0]*11,
        left_offset=1, right_offset=1, left_weights=[2]*4, right_weights=[2]*4,
        certified_cell_program=dict(format=FORMAT, variables=4, atoms=[]))
    target = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^B[:, 0])
    return B, forms, parent, target


def test_minimum_count_width_and_all_orientations_replay_exact_polynomial():
    B, forms, parent, target = fixture()
    problem = prepare(B, target, forms, parent['coefficients'])
    assert problem['minimum_count_states'] == 2
    assert len(problem['variants']) == 6
    for selection in itertools.combinations(range(6), 2):
        try:
            result = replay(problem, list(selection))
        except ValueError:
            continue
        point = construct(parent, result['forms'], result['phase'])
        m = metrics(point)
        assert result['metrics'] == {k: m[k] for k in ('maxQ', 'nnz', 'L1')}


def test_same_syndrome_different_energy_forms_are_preserved():
    B, forms, parent, target = fixture()
    # AND(a,b) XORa is the carry of 1-a+b; it is in the SAME
    # physical-affine syndrome but has different old quadratic contribution.
    forms.append([1, -1, 1, 0, 0])
    problem = prepare(B, target, forms, parent['coefficients'])
    assert len(problem['forms']) == 4
    assert len({v['code'] for v in problem['variants']}) == 3


def test_parent_coefficients_are_accumulated_not_replaced():
    B, forms, parent, target = fixture()
    parent['coefficients'] = root_coefficients(expression(1, [(0, -2), (1, 1)]), 4)
    parent['certified_cell_program']['atoms'] = [dict(id='test', kind='integer_root',
        form=expression(1, [(0, -2), (1, 1)]))]
    problem = prepare(B, target, forms, parent['coefficients'])
    result = replay(problem, problem['warm'])
    m = metrics(construct(parent, result['forms'], result['phase']))
    assert result['metrics'] == {k: m[k] for k in ('maxQ', 'nnz', 'L1')}


def test_impossible_supplied_span_is_not_solver_timeout():
    B, forms, parent, _ = fixture()
    problem = prepare(B, pack(B[:, 0]&B[:, 2]&B[:, 3]), forms, parent['coefficients'])
    assert problem['status'] == 'target_outside_supplied_count_span'


def test_range_and_width_guards_reject_false_primitives():
    B, forms, parent, target = fixture()
    with pytest.raises(ValueError, match='outside0..3'):
        prepare(B, target, [*forms, [0, 4, 0, 0, 0]], parent['coefficients'])
    p = prepare(B, target, forms, parent['coefficients'])
    with pytest.raises(ValueError, match='minimum distinct'):
        replay(p, [0, 1])


def test_offset_is_bounded_in_objective_not_ignored():
    B, forms, parent, target = fixture()
    parent['coefficients'][-1] = 37
    p = prepare(B, target, forms, parent['coefficients'])
    assert replay(p, p['warm'])['metrics']['maxQ'] >= 37
