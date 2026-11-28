import pytest

from sat_qubo.modular_cache import load_modular_cache
from scripts.search_joint_maxq2_radix import (
    prime_power,
    qubo_feature_row,
    subset_residues,
    unit_residues,
    verify_constrained_leaf,
    verify_leaf,
    word_bits,
)


def test_prime_power_classifier():
    assert prime_power(2) == (2, 1)
    assert prime_power(27) == (3, 3)
    assert prime_power(49) == (7, 2)
    assert prime_power(12) is None


def test_word_and_feature_order():
    assert word_bits(2) == ((0, 0), (1, 0), (0, 1), (1, 1))
    assert qubo_feature_row((1, 0, 1)) == (1, 0, 1, 0, 1, 0, 1)


def test_unit_coverage_is_weaker_than_full_coverage_for_prime_power():
    basis = (1, 2, 5)
    assert set(unit_residues(8)) <= subset_residues(8, basis)
    assert subset_residues(8, basis) != set(range(8))


@pytest.mark.parametrize("modulus", [5, 7, 11, 13, 17, 19])
def test_known_catalog_leaf_passes_strict_verifier(modulus):
    entry = load_modular_cache()[(modulus, 1, False)]
    assert not entry[7]
    assert max(map(abs, entry[6])) <= 2
    verified, message, witnesses = verify_leaf(
        modulus, entry[2], entry[3], entry[6]
    )
    assert verified, message
    assert len(witnesses) == len(unit_residues(modulus))


def test_verifier_rejects_zero_modulus_weight():
    entry = load_modular_cache()[(5, 1, False)]
    verified, message, _witnesses = verify_leaf(
        5, (*entry[2], 5), entry[3], entry[6]
    )
    assert not verified
    assert "nonzero modulo" in message


def test_verifier_rejects_coefficient_outside_box():
    entry = load_modular_cache()[(5, 1, False)]
    coefficients = list(entry[6])
    coefficients[0] = 3
    verified, message, _witnesses = verify_leaf(
        5, entry[2], entry[3], coefficients
    )
    assert not verified
    assert "max|Q|=2" in message


def test_constrained_verifier_agrees_on_full_language():
    entry = load_modular_cache()[(11, 1, False)]
    width = len(entry[2])
    full = (1 << (1 << width)) - 1
    verified, message, witnesses = verify_constrained_leaf(
        11, entry[2], entry[3], entry[6], full, full
    )
    assert verified, message
    assert len(witnesses) == len(unit_residues(11))


def test_constrained_verifier_requires_legal_witnesses():
    entry = load_modular_cache()[(11, 1, False)]
    verified, message, _witnesses = verify_constrained_leaf(
        11, entry[2], entry[3], entry[6], 0, 0
    )
    assert not verified
    assert "missing legal zero witnesses" in message
