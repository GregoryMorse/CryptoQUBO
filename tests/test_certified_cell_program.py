import copy
import pytest
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import (FORMAT, sparse_polynomial, coefficients,
    verify_leaf_program, verify_boolean_cell, restrict_atom)


def test_sparse_ir_does_not_allocate_a_global_matrix():
    p = dict(format=FORMAT, variables=50000, atoms=[dict(id='r', kind='integer_root',
        form=expression(-1, [(17, 1), (49999, 2)]))])
    assert len(sparse_polynomial(p)) <= 4
    with pytest.raises(ValueError, match='dense export'):
        coefficients(p)


def test_nonnegative_cell_validation_never_flips_a_negative_energy():
    with pytest.raises(ValueError, match='negative'):
        verify_boolean_cell((-1, 0), 1)  # -x, not a valid nonnegative atom.
    assert verify_boolean_cell((1, 0), 1)['original_energy_sign_preserved']


def test_literal_restriction_and_majority_tag_are_checked_exactly():
    atom = dict(id='r', kind='integer_root', form=expression(0, [(0, 1), (1, 1), (2, 1), (3, -2)]),
        majority=dict(output=3, inputs=[expression(0, [(i, 1)]) for i in range(3)]))
    p = dict(format=FORMAT, variables=4, atoms=[atom])
    q = coefficients(p); verify_leaf_program(dict(variables=4, coefficients=q, certified_cell_program=p))
    bad = copy.deepcopy(p); bad['atoms'][0]['majority']['output'] = 2
    with pytest.raises(ValueError, match='majority tag'):
        sparse_polynomial(bad)
    local = dict(id='b', kind='Boolean_cell', coefficients=[1, 0], ports=[expression(0, [(3, 1)])])
    renamed = restrict_atom(local, [expression(0, [(i, 1)]) for i in range(3)] + [expression(1, [(0, -1)])])
    assert coefficients(dict(format=FORMAT, variables=3, atoms=[renamed])) == [-1, 0, 0, 0, 0, 0, 1]
