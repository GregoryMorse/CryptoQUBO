from __future__ import annotations

import json
from pathlib import Path
import shutil
import sys

from scripts.compose_crt_modular_leaves import (
  catalog_target_one_entries,
  compose_crt_leaf,
)
from sat_qubo.modular_cache import load_modular_cache


ROOT = Path(__file__).resolve().parents[1]


def test_crt_promotion_adds_missing_leaf(tmp_path, monkeypatch) -> None:
  source_cache = ROOT / "sat_qubo/data/qubo_mod_n_eq_k.json"
  cache = tmp_path / "catalog.json"
  shutil.copyfile(source_cache, cache)
  entries = catalog_target_one_entries(source_cache)
  envelope = tmp_path / "composed.json"
  envelope.write_text(json.dumps({
    "records": [compose_crt_leaf(51, [entries[3], entries[17]])],
  }), encoding="utf-8")
  from scripts import promote_crt_composed_leaves as command
  monkeypatch.setattr(sys, "argv", [
    "promote_crt_composed_leaves.py", str(envelope),
    "--cache", str(cache), "--minimum", "51", "--maximum", "51",
  ])
  command.main()
  assert (51, 1, False) in load_modular_cache(cache)
