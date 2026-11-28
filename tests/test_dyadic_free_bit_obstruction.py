import copy
import json
from pathlib import Path
import numpy as np
import pytest
from scripts.certify_dyadic_free_bit_obstruction import derive, inconsistent_rows, verify_record
from scripts.probe_dyadic_joint_orbit_lift import small_control


def test_and_has_even_exact_affine_witness_but_xor_is_affine():
    matrix = np.asarray([[1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]])
    assert inconsistent_rows(matrix, np.asarray([0, 0, 0, 1])) == [0, 1, 2, 3]
    assert inconsistent_rows(matrix, np.asarray([0, 1, 1, 0])) is None


def test_small_positive_control_is_not_excluded():
    result = derive(small_control())
    assert not result['all_affine_phases_impossible']
    assert verify_record(small_control(), result)


def parent():
    root = Path(__file__).resolve().parents[1]
    path = root/'research_results/compact_campaign_20261001/round264/parent512_portfolio.json'
    return json.loads(path.read_text())['representatives'][0]['certificate']


def test_complete_parent_obstruction_is_exact_and_local():
    leaf = parent()
    result = derive(leaf)
    assert 5 in result['closing_coordinates']
    assert result['all_affine_phases_impossible']
    assert not result['global_infeasibility_proved']
    assert verify_record(leaf, result)


def test_exported_carry_tamper_fails_closed():
    leaf = parent()
    result = copy.deepcopy(derive(leaf))
    result['proofs'][0]['base_carry'][0] ^= 1
    with pytest.raises(ValueError, match='base_carry'):
        verify_record(leaf, result)


def test_incorrect_all_phase_claim_fails_closed():
    leaf = parent()
    result = derive(leaf)
    result['closing_coordinates'] = []
    with pytest.raises(ValueError, match='all-phase'):
        verify_record(leaf, result)
