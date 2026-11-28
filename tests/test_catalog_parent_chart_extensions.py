import json
from pathlib import Path

from scripts.scan_catalog_parent_chart_extensions import (
  catalog_sources,
  extension_edges,
)


def _write_catalog(path: Path):
  path.write_text(json.dumps({"entries": [
    {
      "modulus": 3, "relation": "fixed_product", "target": 1,
      "left_basis": [1, 1], "right_basis": [1, 1],
      "coefficients": [0], "auxiliary_one_sets": [],
    },
    {
      "modulus": 4, "relation": "fixed_product", "target": 0,
      "left_basis": [1, 2], "right_basis": [1, 2],
      "coefficients": [0], "auxiliary_one_sets": [],
    },
    {
      "modulus": 4, "relation": "square", "target": None,
      "left_basis": [1, 2], "right_basis": [],
      "coefficients": [0], "auxiliary_one_sets": [],
    },
  ]}), encoding="utf-8")


def test_catalog_sources_keep_only_smaller_zero_aux_target_one(tmp_path):
  path = tmp_path / "catalog.json"
  _write_catalog(path)
  sources = catalog_sources(path, 5)
  assert len(sources) == 1
  assert sources[0]["modulus"] == 3


def test_extension_edges_preserve_parent_prefixes(tmp_path):
  path = tmp_path / "catalog.json"
  _write_catalog(path)
  edges = extension_edges(path, 5, 6)
  assert edges
  assert all(edge["left_basis"][:2] == [1, 1] for edge in edges)
  assert all(edge["right_basis"][:2] == [1, 1] for edge in edges)
  assert all(len(edge["left_basis"]) + len(edge["right_basis"]) == 6 for edge in edges)
