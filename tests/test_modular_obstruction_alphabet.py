from pathlib import Path

from scripts.summarize_modular_obstruction_alphabet import summarize


ROOT = Path(__file__).resolve().parents[1]


def test_p31_exact_circuit_catalog_has_many_inequivalent_predicates():
  result = summarize([
    ROOT / "research_results" / "linear_leaf" / "p31_state_circuits",
    ROOT / "research_results" / "linear_leaf"
    / "p31_state_circuits_target_23_27_v2",
  ])
  assert result["constraint_count"] == 35
  assert result["minimum_inequivalent_templates"] == 17
  assert result["arity_minimum"] == 6
  assert result["arity_maximum"] == 12
  assert not result["classification_complete"]
  assert not result["finite_uniform_alphabet_proved"]


def test_p31_redundant_radix_sample_has_three_proven_predicate_classes():
  result = summarize([
    ROOT / "research_results" / "linear_leaf"
    / "p31_radix_124715_state_circuits",
  ])
  assert result["constraint_count"] == 7
  assert result["minimum_inequivalent_templates"] == 3
  assert result["arity_minimum"] == 8
  assert result["arity_maximum"] == 10
  assert not result["classification_complete"]
  assert not result["finite_uniform_alphabet_proved"]
