import json

from scripts.summarize_dyadic_vector_cell_windows import (
  effective_status, summarize,
)


def test_summary_separates_grammars_and_rejects_no_positive(tmp_path):
  records = (
    {
      "format": "cryptoqubo.dyadic-vector-cell-window.v1",
      "backend": "gf2-lift", "coefficient_bound": 4,
      "removal_count": 3, "status": "not_found", "verified": False,
      "input_triples_completed": 4, "exact_decoder_tests": 12,
      "seconds": 1.5,
    },
    {
      "format": "cryptoqubo.dyadic-vector-cell-cascade.v1",
      "backend": "exact", "coefficient_bound": 2,
      "removal_count": 4, "status": "sat", "verified": True,
      "input_triples_completed": 2, "distinct_decoder_tests": 7,
      "generated_compositions": 20, "seconds": 2.0,
    },
  )
  for index, record in enumerate(records):
    (tmp_path / f"{index}.json").write_text(json.dumps(record))
  result = summarize(tmp_path)
  assert result["campaign_records"] == 2
  assert result["verified_sat"] == 1
  assert {group["grammar"] for group in result["groups"]} == {
    "single", "cascade",
  }


def test_summary_rejects_unverified_sat(tmp_path):
  record = {
    "format": "cryptoqubo.dyadic-vector-cell-window.v1",
    "status": "sat", "verified": False,
  }
  (tmp_path / "bad.json").write_text(json.dumps(record))
  try:
    summarize(tmp_path)
  except AssertionError:
    pass
  else:
    raise AssertionError("unverified SAT must not enter the campaign summary")


def test_legacy_complete_not_found_is_normalized_to_exhausted():
  assert effective_status({
    "format": "cryptoqubo.dyadic-vector-cell-cascade.v1",
    "status": "not_found", "input_triples": 10,
    "input_triples_completed": 10,
  }) == "exhausted"
