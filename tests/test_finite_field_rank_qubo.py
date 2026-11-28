import pytest

from compiler.finite_field_rank_qubo import (
  synthesize_gf2_rank_deficient_qubo,
)


def test_dual_finite_field_model_builds_and_runs():
  pytest.importorskip("pycryptosat")
  # Five lifted variables give 16 quadratic coefficients, while this dense
  # nontrivial relation supplies the 15 true rows required by the facet
  # ansatz.  The test exercises both the XOR and ternary modular networks.
  table = tuple(index != 15 for index in range(16))
  result = synthesize_gf2_rank_deficient_qubo(
    table,
    4,
    1,
    require_gf3_singularity=True,
    forbid_semantic_coordinate_aliases=True,
    maximum_iterations=1,
    time_limit=5,
  )
  assert result.status in {"sat", "unknown", "gf2-ansatz-unsat"}
  assert result.sat_variables > 0
  assert result.sat_clauses > 0


def test_mod2_quadratic_rank_validation():
  with pytest.raises(ValueError, match="0, 2, or 4"):
    synthesize_gf2_rank_deficient_qubo(
      (True,) * 16,
      4,
      1,
      minimum_mod2_quadratic_rank=3,
    )


def test_fixed_auxiliary_label_validation():
  with pytest.raises(ValueError, match="must satisfy"):
    synthesize_gf2_rank_deficient_qubo(
      tuple(index != 15 for index in range(16)),
      4,
      1,
      fixed_auxiliary_labels=((15, 0, 1),),
      maximum_iterations=1,
    )


def test_lazy_trade_separation_builds_and_runs():
  pytest.importorskip("pycryptosat")
  table = tuple(index != 15 for index in range(16))
  result = synthesize_gf2_rank_deficient_qubo(
    table,
    4,
    1,
    lazy_trade_constraints=True,
    trade_clause_batch=4,
    maximum_iterations=2,
    time_limit=5,
  )
  assert result.status in {"sat", "unknown", "gf2-ansatz-unsat"}
  assert result.sat_variables > 0
  assert result.sat_clauses > 0
