import json
from pathlib import Path

import pytest

from compiler.modular_quotient_leaf import (
  verify_modular_quotient_leaf_certificate,
)
from scripts.promote_modular_quotient_one_state_mip import promote


ROOT = Path(__file__).resolve().parents[1]


def test_normalized_margin_result_promotes_to_an_exact_leaf():
  source = (
    ROOT / "research_results" / "linear_leaf"
    / "p31_one_state_mip_normalized_margin.json"
  )
  payload = json.loads(source.read_text(encoding="utf-8"))
  leaf = promote(payload, source.as_posix())
  valid, message = verify_modular_quotient_leaf_certificate(leaf)
  assert valid, message
  assert max(map(abs, leaf["result"]["coefficients"])) == 655
  assert leaf["provenance"]["objective"] == "normalized-margin"


def test_structural_fallback_requires_an_explicit_nonstructural_override():
  source = (
    ROOT / "research_results" / "linear_leaf" / "state_ladder"
    / "p19_state1_arithmetic_boundary.json"
  )
  payload = json.loads(source.read_text(encoding="utf-8"))
  assert payload["exact_recovery"] == (
    "unrestricted-fixed-witness-fallback"
  )
  with pytest.raises(ValueError, match="not structural template evidence"):
    promote(payload, source.as_posix())

  leaf = promote(
    payload,
    source.as_posix(),
    allow_template_fallback=True,
  )
  valid, message = verify_modular_quotient_leaf_certificate(leaf)
  assert valid, message
  assert leaf["provenance"]["exact_recovery"] == (
    "unrestricted-fixed-witness-fallback"
  )


def test_p23_fallback_is_preserved_as_a_compact_unrestricted_leaf():
  path = (
    ROOT / "research_results" / "linear_leaf" / "state_ladder"
    / "p23_state1_fixed_state_total_l1_unrestricted_leaf.json"
  )
  leaf = json.loads(path.read_text(encoding="utf-8"))
  valid, message = verify_modular_quotient_leaf_certificate(leaf)
  assert valid, message
  assert leaf["provenance"]["exact_recovery"] == (
    "unrestricted-fixed-witness-fallback"
  )
  coefficients = leaf["result"]["coefficients"]
  assert max(map(abs, coefficients)) == 69
  assert sum(value != 0 for value in coefficients) == 117
