import pytest

from scripts.search_maxq2_template_radix_labels import (
    diverse_templates,
    energy_support,
    observed_templates,
    permute_basis,
    permute_coefficients,
    solve_template,
)
from scripts.search_joint_maxq2_radix import verify_leaf


def test_safe_coordinate_permutation_preserves_verified_leaf():
    template = observed_templates([17])[0]
    permutation = (4, 1, 2, 3, 0, 9, 6, 7, 8, 5)
    coefficients = permute_coefficients(template["coefficients"], permutation)
    left, right = permute_basis(
        template["source_left_basis"],
        template["source_right_basis"],
        permutation,
    )
    verified, message, _witnesses = verify_leaf(17, left, right, coefficients)
    assert verified, message


def test_observed_templates_are_nonnegative_maxq2_5_by_5():
    templates = observed_templates([17, 19])
    assert templates
    assert {template["source_modulus"] for template in templates} == {17, 19}
    for template in templates:
        zeros, minimum, maximum = energy_support(template["coefficients"], 5, 5)
        assert minimum == 0
        assert maximum >= minimum
        assert len(zeros) == template["zero_support_size"]
        assert max(map(abs, template["coefficients"])) <= 2


def test_diverse_selection_is_deterministic_and_bounded():
    first = diverse_templates([17, 19], 6)
    second = diverse_templates([17, 19], 6)
    assert first == second
    assert len(first) == 6
    assert {row["source_modulus"] for row in first} == {17, 19}


def test_p23_transfer_is_exactly_blocked_by_fixed_zero_support():
    template = max(observed_templates([17, 19]), key=lambda row: row["zero_support_size"])
    assert template["zero_support_size"] == 18
    result = solve_template(
        23, 5, 5, template["coefficients"],
        timeout=1.0, threads=1, seed=0,
    )
    assert result["status"] == "unsat"
    assert result["solver_status"] == "exact_zero_support_cardinality_unsat"
    assert result["unsat_certificate"]["available_zero_rows"] == 18
    assert result["unsat_certificate"]["required_unit_semantics"] == 22
    assert result["node_count"] == 0


def test_label_model_recovers_source_modulus_after_safe_permutation():
    pytest.importorskip("gurobipy")
    template = observed_templates([17])[0]
    permutation = (4, 1, 2, 3, 0, 9, 6, 7, 8, 5)
    coefficients = permute_coefficients(template["coefficients"], permutation)
    try:
        result = solve_template(
            17, 5, 5, coefficients,
            timeout=30.0, threads=1, seed=0,
            metadata={"control": "safe-permutation-source-recovery"},
        )
    except Exception as error:
        if "license" in str(error).lower() or "user name mismatch" in str(error).lower():
            pytest.skip(f"Gurobi license unavailable: {error}")
        raise
    assert result["status"] == "sat"
    assert result["verified"]
