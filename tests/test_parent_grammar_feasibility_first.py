import json

from scripts.search_parent_grammar_feasibility_first import candidate_pairs


def test_width5_by_width6_parent_grammar_has_160_pairs(tmp_path):
  left = tmp_path / "left.json"
  right = tmp_path / "right.json"
  left.write_text(json.dumps([[1, 2, 5, 8, 12]]), encoding="utf-8")
  right.write_text(json.dumps([[1, 1, 2, index, 6, 10] for index in range(160)]), encoding="utf-8")
  pairs = candidate_pairs(left, right)
  assert len(pairs) == 160
  assert all(len(l) == 5 and len(r) == 6 for l, r in pairs)
