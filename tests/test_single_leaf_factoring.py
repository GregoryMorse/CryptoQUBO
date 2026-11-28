import dimod
import pytest

from scripts.analyze_dwave_single_leaf_factoring import (
    single_leaf_factoring_bqm,
    witness_sample,
)


def test_single_leaf_factoring_small_zero_set_is_exact():
    bqm, metadata = single_leaf_factoring_bqm(9, 2, 2)
    samples = dimod.ExactSolver().sample(bqm)
    factor_pairs = set()
    for sample, energy in samples.data(["sample", "energy"]):
        if energy != pytest.approx(0):
            continue
        left = sum(sample[f"p{bit}"] << bit for bit in range(2))
        right = sum(sample[f"q{bit}"] << bit for bit in range(2))
        factor_pairs.add((int(left), int(right)))
    assert factor_pairs == {(3, 3)}
    assert bqm.energy(witness_sample(metadata, 3, 3)) == pytest.approx(0)


@pytest.mark.parametrize(
    ("left", "right"),
    ((137, 251), (4079, 1117), (25903, 25219)),
)
def test_single_leaf_factoring_witness_and_coefficient_bounds(left, right):
    bqm, metadata = single_leaf_factoring_bqm(
        left * right, left.bit_length(), right.bit_length()
    )
    assert bqm.energy(witness_sample(metadata, left, right)) == pytest.approx(0)
    assert max(map(abs, bqm.quadratic.values())) <= 4
    assert max(map(abs, bqm.linear.values())) <= 9
    assert metadata["modulus"] > (
        (1 << left.bit_length()) - 1
    ) * ((1 << right.bit_length()) - 1)


def test_factor_ported_wallace_leaf_preserves_witness_and_bounds_degree():
    left, right = 2939, 3343
    bqm, metadata = single_leaf_factoring_bqm(
        left * right, 12, 12, factor_ports=True
    )
    assert bqm.energy(witness_sample(metadata, left, right)) == pytest.approx(0)
    assert metadata["factor_ports"]
    left_bits = right_bits = 12
    assert len(bqm.variables) == (
        5 * left_bits * right_bits - 3 * left_bits - right_bits + 4
    )
    assert len(bqm.quadratic) == (
        15 * left_bits * right_bits - 15 * left_bits
        - 8 * right_bits + 13
    )
    assert max(bqm.degree(variable) for variable in bqm.variables) <= 8
    assert max(map(abs, bqm.quadratic.values())) <= 4
    assert max(map(abs, bqm.linear.values())) <= 9
