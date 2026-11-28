import json
from pathlib import Path

import pytest

from compiler.modular_first_jet import (
  expand_modular_first_jet,
  modular_jet_pair_dimension,
  modular_jet_scalar_dimension,
)
from scripts.analyze_modular_chart_channels import analyze


ROOT = Path(__file__).resolve().parents[1]
LADDER = ROOT / "research_results" / "linear_leaf" / "state_ladder"
FIRST_JET = ROOT / "research_results" / "linear_leaf" / "first_jet"


def test_compact_first_jet_round_trips_every_exact_two_channel_leaf():
  names = (
    "p13_state1_arithmetic_boundary_channels2_leaf.json",
    "p17_state1_arithmetic_boundary_channels2_leaf.json",
    "p19_state1_arithmetic_boundary_channels2_fixed_state_total_l1_leaf.json",
    "p23_state1_arithmetic_boundary_channels2_leaf.json",
  )
  for name in names:
    leaf = json.loads((LADDER / name).read_text())
    compact = analyze(leaf, 2)
    compact["classes"] = tuple(
      {key: value for key, value in item.items() if key != "points"}
      for item in compact["classes"]
    )
    assert expand_modular_first_jet(compact) == tuple(
      leaf["result"]["coefficients"]
    )


def test_first_jet_description_has_linear_parameter_count():
  leaf = json.loads(
    (LADDER / "p23_state1_arithmetic_boundary_channels2_leaf.json").read_text()
  )
  compact = analyze(leaf, 2)
  scalar_count = (
    1 + len(compact["base_linear"]) + 4
    + sum(len(item["polynomial"]) for item in compact["classes"])
  )
  assert scalar_count == 1 + 15 + 4 + 2 * len(compact["classes"])
  assert scalar_count < len(leaf["result"]["coefficients"])


@pytest.mark.parametrize(
  "name,channels",
  (
    ("p29_free_bit_boundary_channels3.json", 3),
    ("p31_unrestricted_boundary_channels4_l1.json", 4),
  ),
)
def test_bit_affine_width_five_jets_round_trip_exactly(name, channels):
  source = json.loads((LADDER / name).read_text(encoding="utf-8"))
  assert source["status"] == "sat"
  assert source["verification"] == (
    "exact exhaustive global verification passed"
  )
  compact = analyze(source, channels)
  assert compact["boundary"]["template"] == "bit-affine"
  assert expand_modular_first_jet(compact) == tuple(
    source["result"]["coefficients"]
  )
  stored = json.loads(
    (FIRST_JET / f"p{source['modulus']}.json").read_text(encoding="utf-8")
  )
  assert expand_modular_first_jet(stored) == tuple(
    source["result"]["coefficients"]
  )


def test_p29_three_channels_are_insufficient_for_four_exact_states():
  for seed in range(101, 105):
    source = json.loads(
      (
        LADDER
        / f"p29_s{seed}_unrestricted_boundary_channels3_fixed.json"
      ).read_text(encoding="utf-8")
    )
    assert source["status"] == "infeasible"
    assert source["node_count"] == 1.0

    four = json.loads(
      (
        LADDER
        / f"p29_s{seed}_unrestricted_boundary_channels4_fixed.json"
      ).read_text(encoding="utf-8")
    )
    assert four["status"] == "sat"
    assert four["verification"] == (
      "exact exhaustive global verification passed"
    )

  global_three = json.loads(
    (LADDER / "p29_free_bit_boundary_channels3.json").read_text(
      encoding="utf-8"
    )
  )
  assert global_three["status"] == "sat"
  assert global_three["exact_recovery"] == (
    "direct-rational-reconstruction"
  )
  assert global_three["verification"] == (
    "exact exhaustive global verification passed"
  )
  fixed_two = json.loads(
    (
      LADDER / "p29_c3state_unrestricted_boundary_channels2_fixed.json"
    ).read_text(encoding="utf-8")
  )
  assert fixed_two["status"] == "infeasible"
  assert fixed_two["node_count"] == 1.0


def test_width_minus_one_jet_is_only_codimension_three():
  for width in range(2, 9):
    visible = 3 * width
    unrestricted_pairs = visible * (visible - 1) // 2
    assert modular_jet_pair_dimension(width, width - 1) == (
      unrestricted_pairs - 3
    )
    full_qubo_scalars = 1 + (visible + 1) + visible * (visible + 1) // 2
    assert modular_jet_scalar_dimension(width, width - 1) == (
      full_qubo_scalars - 3
    )
    assert modular_jet_scalar_dimension(width, width) == full_qubo_scalars


def test_actual_global_channel_minimum_claims_are_family_qualified():
  p13 = json.loads(
    (LADDER / "p13_state1_column_sum.json").read_text(encoding="utf-8")
  )
  assert p13["status"] == "sat"
  assert p13["state_boundary_template"] == "unrestricted"
  assert p13["base_chart_template"] == "column-sum"
  assert p13["verification"] == "exact exhaustive global verification passed"

  for prime in (17, 19):
    one = json.loads(
      (LADDER / f"p{prime}_state1_column_sum.json").read_text(
        encoding="utf-8"
      )
    )
    assert one["status"] == "infeasible"
    assert one["state_boundary_template"] == "unrestricted"
    assert one["base_chart_template"] == "column-sum"

  p23 = json.loads(
    (
      LADDER / "p23_state1_column_sum_unrestricted_boundary.json"
    ).read_text(encoding="utf-8")
  )
  assert p23["status"] == "unknown"
  assert p23["mip_status"] == 9

  p31 = json.loads(
    (LADDER / "p31_free_bit_boundary_channels3.json").read_text(
      encoding="utf-8"
    )
  )
  assert p31["status"] == "unknown"
  assert p31["mip_status"] == 9
