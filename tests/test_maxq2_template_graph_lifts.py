from scripts.search_maxq2_template_graph_lifts import (
    LiftCandidate,
    canonical_dedupe,
    energy_vector,
    enumerate_bounded_two_edits,
    enumerate_one_edits,
    feature_columns,
)
from scripts.search_maxq2_template_radix_labels import energy_support


def _constant_template(width=2):
    # Ordering at width two: two linear, one quadratic, constant.
    return {
        "source_modulus": 3,
        "source": "synthetic",
        "coefficients": [0, 0, 0, 1],
        "zero_support_size": 0,
    }


def test_feature_columns_match_reference_energy_support():
    coefficients = (1, -1, 2, 1)
    energies = energy_vector(coefficients, feature_columns(2))
    zeros, minimum, maximum = energy_support(coefficients, 1, 1)
    assert sum(value == 0 for value in energies) == len(zeros)
    assert min(energies) == minimum
    assert max(energies) == maximum


def test_radius_one_is_complete_and_retains_only_valid_enrichment():
    candidates, stats = enumerate_one_edits(
        [_constant_template()], width=2, required_zeros=2
    )
    # 3 nonconstant coefficients each have four alternatives.  The constant
    # has one alternative because it must stay in {1,2} and starts at one.
    assert stats["evaluated_edits"] == 13
    assert candidates
    columns = feature_columns(2)
    for candidate in candidates:
        energies = energy_vector(candidate.coefficients, columns)
        assert min(energies) >= 0
        assert energies[0] >= 1
        assert sum(value == 0 for value in energies) >= 2
        assert len(candidate.edits) == 1


def test_bounded_radius_two_respects_budget_and_is_deterministic():
    first, first_stats = enumerate_bounded_two_edits(
        [_constant_template()], width=2, required_zeros=1,
        promising_moves=8, budget=3,
    )
    second, second_stats = enumerate_bounded_two_edits(
        [_constant_template()], width=2, required_zeros=1,
        promising_moves=8, budget=3,
    )
    assert first == second
    assert first_stats == second_stats
    assert first_stats["evaluated_pairs"] <= 3


def test_exact_graph_dedupe_removes_coordinate_permutation():
    first = LiftCandidate(
        coefficients=(1, -1, 2, 1), source_modulus=3, source="a",
        edits=((0, 0, 1),), zero_count=2, minimum_energy=0,
        maximum_energy=3, nnz=4, l1=5,
    )
    # Swap the two coordinates.  The graph is exactly isomorphic.
    second = LiftCandidate(
        coefficients=(-1, 1, 2, 1), source_modulus=3, source="b",
        edits=((1, 0, 1),), zero_count=2, minimum_energy=0,
        maximum_energy=3, nnz=4, l1=5,
    )
    representatives, stats = canonical_dedupe(
        [first, second], left_width=1, right_width=1
    )
    assert len(representatives) == 1
    assert stats["isomorphic_duplicates_removed"] == 1
