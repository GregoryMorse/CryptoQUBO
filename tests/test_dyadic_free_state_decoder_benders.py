from __future__ import annotations

from scripts.search_dyadic_free_state_decoder_benders import (
  _margins,
  _problem,
  _read_free_state_cuts,
)


def test_frontier_problem_and_warm_decoder_are_exact():
  bits, features, packed, inverse, targets, warm, labels = _problem(10, 5)
  assert bits.shape == (1 << 14, 14)
  assert features.shape == (1 << 14, 106)
  assert len(set(packed)) == 512
  assert all(inverse[value] == row for row, value in enumerate(packed))
  assert warm["state_weights"] == (64, 256, 256, 384, 512)
  assert len(warm["words"]) == len(targets) == len(labels) == 512


def test_deterministic_margins_have_one_zero_per_semantic():
  _bits, _features, packed, _inverse, _targets, warm, _labels = _problem(10, 5)
  margins = _margins(packed, warm["words"], 5)
  assert len(margins) == 1 << 14
  assert sum(margins == 0) == 512
  assert sum(margins == 1) == (1 << 14) - 512
  for row, word in enumerate(warm["words"]):
    block = margins[(packed[row] << 5):((packed[row] + 1) << 5)]
    assert sum(block == 0) == 1
    assert block[word] == 0


def test_free_state_cut_reader_deduplicates(tmp_path):
  path = tmp_path / "cuts.json"
  path.write_text(
    '{"format":"cryptoqubo.dyadic-free-state-decoder-benders.v1",'
    '"exponent":10,"state_count":5,"cuts":['
    '{"rows":[3,1],"words":[7,2]},'
    '{"rows":[1,3],"words":[2,7]}]}',
    encoding="utf-8",
  )
  assert _read_free_state_cuts((path,), 10, 5) == (((1, 2), (3, 7)),)
