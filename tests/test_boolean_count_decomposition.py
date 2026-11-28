import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.boolean_count_decomposition import decompose, subset_cnf


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_literal_three_input_count_has_a_complete_affine_Boolean_decomposition():
    p = prepare(cube(3))
    source = [0, 1, 1, 1]
    result = decompose(p, source, seconds=3)
    assert result['forms'] is not None and result['new_physical_variables'] == 0
    assert sum(map(np.asarray, result['forms'])).tolist() == source
    for form in result['forms']:
        assert set(p['A']@np.asarray(form)) <= {0, 1}


def test_four_input_promised_count_is_not_assumed_a_three_wire_majority():
    # Every Boolean-affine readout on this15-vertex care is a literal or
    # constant;four distinct unit coefficients cannot be supplied by three.
    p = prepare(cube(4)[:-1])
    result = decompose(p, [0, 1, 1, 1, 1], seconds=3)
    assert result['status'] == 'exact_THIS_three_affine_Boolean_decomposition_excluded'
    assert result['independent_RUP']['empty_clause_verified']
    from scripts.certify_affine_root_enumeration import replay_rup
    clauses, variables = subset_cnf(p, [0, 1, 1, 1, 1], result['encoded_row_indices_in_order'])
    assert variables == result['CNF_variables'] and len(clauses) == result['CNF_clauses']
    assert replay_rup(clauses, result['proof_lines'], variables)['empty_clause_verified']


def test_promised_four_input_count_is_recovered_with_four_readouts():
    p = prepare(cube(4)[:-1])
    result = decompose(p, [0, 1, 1, 1, 1], seconds=3, readouts=4)
    assert len(result['forms']) == 4
    assert sum(map(np.asarray, result['forms'])).tolist() == [0, 1, 1, 1, 1]


def test_centered_five_input_count_recovers_the_required_offset():
    p = prepare(cube(5)[1:-1])
    result = decompose(p, [-1, 1, 1, 1, 1, 1], seconds=3, readouts=5, shift=1)
    assert len(result['forms']) == 5
    assert sum(map(np.asarray, result['forms'])).tolist() == [0, 1, 1, 1, 1, 1]


def test_out_of_range_count_and_nonunimodular_care_rejected():
    with pytest.raises(ValueError, match='outside0..3'):
        decompose(prepare(cube(4)), [0, 1, 1, 1, 1])
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        decompose(prepare(B), [0, 1, 1, 1])
