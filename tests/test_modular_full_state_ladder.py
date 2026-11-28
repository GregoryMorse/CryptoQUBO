from pathlib import Path

from scripts.summarize_modular_full_state_ladder import summarize


ROOT = Path(__file__).resolve().parents[1]


def test_exact_full_state_ladder_keeps_trade_and_exposure_scopes_separate():
  result = summarize(
    [
      ROOT / "research_results" / "linear_leaf" / "small",
      ROOT / "research_results" / "linear_leaf" / "state_ladder",
    ],
    ROOT / "research_results" / "linear_leaf" / "trade_ladder.json",
  )
  records = {record["modulus"]: record for record in result["records"]}
  for modulus in (3, 5, 7, 11):
    assert records[modulus]["exact_full_state_upper_bound"] == 0
    assert records[modulus]["full_exposure_status"] == "exact_upper_bound"
    assert records[modulus]["exact_full_leaf"] is not None
  for modulus in (13, 17, 19, 23, 29, 31):
    assert records[modulus]["exact_full_state_upper_bound"] == 1
    assert records[modulus]["full_exposure_status"] == "exact_upper_bound"
    assert records[modulus]["exact_full_leaf"] is not None
  for modulus in (37, 41, 43, 47, 53, 59, 61):
    assert records[modulus]["exact_full_state_upper_bound"] is None
    assert records[modulus]["full_exposure_status"] == "unresolved"
  assert records[47][
    "trade_state_lower_bound_for_fixed_bounded_quotient"
  ] == 2
