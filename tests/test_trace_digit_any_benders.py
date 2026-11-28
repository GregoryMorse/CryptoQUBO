import copy
import numpy as np
import pytest

from scripts.search_trace_digit_any_benders import case_digest, descriptor, verify_record
from scripts.search_trace_radix_coordinate_cells import coordinate_case
from scripts.search_dyadic_sat_lp_any import selection_cnf


def test_known512_search_selectors_are_not_hidden_auxiliaries():
    case = coordinate_case(9, (7, 6, 4, 4), (5, 7, 4, 0, 0))
    energy = case['integerF'] @ np.asarray(case['known_cell_q'])
    assert np.all(energy >= 0)
    assert np.all(energy[~case['valid']] >= 1)
    assert all(any(energy[row] == 0 for row in group) for group in case['groups'])
    variables, clauses = selection_cnf(case['groups'])
    assert len(variables) == 32
    assert len(clauses) == 32
    assert len(case['problem']['masks']) == 8


def test_unresolved_record_never_claims_infeasibility():
    case = coordinate_case(9, (7, 6, 4, 4), (5, 7, 4, 0, 0))
    record = dict(**descriptor(case), case_sha256=case_digest(case),
                  status='unresolved', exact_Farkas_conflicts=[], best_certificate=None)
    result = verify_record(record)
    assert not result['scoped_negative_verified']
    assert not result['complete_leaf_verified']
    bad = copy.deepcopy(record)
    bad['radix'][0] = 5
    with pytest.raises(ValueError, match='identity mismatch'):
        verify_record(bad)


def test_exact_negative_requires_independent_empty_clause_proof():
    case = coordinate_case(9, (7, 6, 4, 4), (5, 7, 4, 0, 0))
    record = dict(**descriptor(case), case_sha256=case_digest(case),
                  status='exact_fixed_coordinate_ANY_infeasible', exact_Farkas_conflicts=[],
                  best_certificate=None, SAT_proof_RUP_lines=['0'])
    with pytest.raises(ValueError, match='not RUP'):
        verify_record(record)
