from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.affine_boolean_bank_audit import audit, minor_pattern, fingerprint, replay


def exhaustive(problem):
    found = {}
    for bits in product((0, 1), repeat=problem['A'].shape[1]):
        if bits[0]:
            continue
        form = list(map(int, problem['numerator'] @ np.asarray(bits, dtype=np.int64)))
        values = problem['A'] @ np.asarray(form, dtype=np.int64)
        if 2*form[0]+sum(form[1:]) == 1 and np.all((values == 0) | (values == 1)):
            found[minor_pattern(problem, form)] = form
    return found


def test_full_cube_audit_matches_all_affine_Boolean_functions():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    problem = prepare(B); expected = exhaustive(problem)
    assert len(expected) == 3
    result = audit(problem, [], seconds=2)
    assert {minor_pattern(problem, f) for f in result['new_forms']} == set(expected)
    if result['bank_complete']:
        assert replay(problem, [], result)['empty_clause_verified']


def test_majority_output_chart_has_eight_free_readouts_including_parity():
    raw = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    B = np.column_stack((raw, (raw.sum(axis=1) >= 2).astype(np.int64)))
    problem = prepare(B); expected = exhaustive(problem)
    assert len(expected) == 8
    assert [0, 1, 1, 1, -2] in expected.values()  # XOR3=x+y+z-2*MAJ3.
    known = [next(iter(expected.values()))]
    result = audit(problem, known, seconds=2)
    assert {minor_pattern(problem, f) for f in [*known, *result['new_forms']]} == set(expected)
    if result['bank_complete']:
        bad = dict(result, source_fingerprint='wrong')
        with pytest.raises(ValueError, match='source-bound'):
            replay(problem, known, bad)


def test_nonantipodal_care_and_false_exclusions_are_rejected():
    B = np.asarray([[0, 0], [1, 0], [0, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='antipodal'):
        fingerprint(prepare(B), [])
    cube = prepare(np.asarray([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=np.int64))
    with pytest.raises(ValueError):
        audit(cube, [[0, 2, -1]], seconds=.5)
