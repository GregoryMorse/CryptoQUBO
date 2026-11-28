import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.parity_majority_labels import synthesize, subset_cnf
from scripts.certify_affine_root_enumeration import replay_rup


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_joint_label_is_not_fixed_before_recovering_three_Boolean_readouts():
    p = prepare(cube(3))
    parity = [0, 1, 1, 1]
    r = synthesize(p, parity, seconds=3)
    assert r['status'] == 'exact_full_care_joint_Boolean_label'
    assert len(r['forms']) == 3 and r['new_physical_variables'] == 0
    assert (np.asarray(r['count_form']) % 2).tolist() == parity
    assert sum(map(np.asarray, r['forms'])).tolist() == r['count_form']
    for f in r['forms']:
        assert set(p['A']@np.asarray(f)) <= {0, 1}


def test_one_affine_Boolean_readout_cannot_compute_two_bit_XOR_and_proof_rebuilds():
    p = prepare(cube(2))
    r = synthesize(p, [0, 1, 1], seconds=3, readouts=1)
    assert r['status'] == 'exact_THIS_parity_affine_Boolean_readouts_excluded'
    cnf, variables = subset_cnf(p, [0, 1, 1], r['encoded_row_indices_in_order'], readouts=1)
    assert variables == r['CNF_variables'] and len(cnf) == r['CNF_clauses']
    assert replay_rup(cnf, r['proof_lines'], variables)['empty_clause_verified']


def test_offset_parity_is_retained_and_promised_hidden_wires_are_allowed():
    p = prepare(cube(3)[:-1])
    r = synthesize(p, [1, 1, 1, 1], seconds=3)
    assert r['forms'] is not None
    assert (np.asarray(r['count_form']) % 2).tolist() == [1, 1, 1, 1]
    assert set(p['A']@np.asarray(r['count_form'])) <= {0, 1, 2, 3}


def test_nonunimodular_and_invalid_parity_rejected():
    p = prepare(cube(2))
    with pytest.raises(ValueError, match='parity'):
        synthesize(p, [0, 1, 2])
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        synthesize(prepare(B), [0, 1, 1, 1])
