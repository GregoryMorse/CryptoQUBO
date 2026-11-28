import json

from scripts.merge_duplicated_output_gadget_census import merge


def test_merge_requires_complete_nonconflicting_code_range(tmp_path):
  common = {
    "input_count": 1,
    "physical_variables": 3,
    "output_copies": 2,
    "coefficient_bound": 2,
    "total_functions": 2,
  }
  paths = []
  for code in range(2):
    path = tmp_path / f"{code}.json"
    path.write_text(json.dumps({
      **common,
      "records": [{"function_code": code, "status": "sat"}],
    }), encoding="utf-8")
    paths.append(path)
  result = merge(paths)
  assert [record["function_code"] for record in result["records"]] == [0, 1]
