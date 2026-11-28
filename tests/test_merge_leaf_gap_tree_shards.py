from __future__ import annotations

import pytest

from scripts.merge_leaf_gap_tree_shards import merge_payloads


def _payload(status: str) -> dict:
  return {
    "status": status,
    "scope": {"maximum_modulus": 2},
    "nodes": [{
      "id": "root", "modulus": 2, "depth": 0,
      "left_basis": [1], "right_basis": [1],
      "coefficients": [1, -2, -2, 2],
    }],
    "edges": [],
  }


def test_running_snapshot_is_rejected_by_default():
  with pytest.raises(ValueError):
    merge_payloads([_payload("running")])


def test_running_snapshot_is_labelled_and_retains_exact_positive_nodes():
  merged = merge_payloads(
    [_payload("running")], allow_running_snapshots=True,
  )
  assert merged["status"] == "observed_snapshot"
  assert merged["covered_moduli"] == 1
  assert merged["q2_moduli"] == [2]


def test_complete_inputs_remain_complete():
  merged = merge_payloads([_payload("complete")])
  assert merged["status"] == "complete"

