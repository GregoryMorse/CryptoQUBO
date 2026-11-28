import json
from fractions import Fraction
from pathlib import Path

from compiler.modular_quotient_leaf import (
  verify_modular_quotient_leaf_certificate,
)


ROOT = Path(__file__).resolve().parents[1]
LADDER = ROOT / "research_results" / "linear_leaf" / "state_ladder"


def _load(name: str):
  return json.loads((LADDER / name).read_text(encoding="utf-8"))


def _pair_coefficients(payload):
  result = payload["result"]
  count = int(result["input_count"]) + int(result["auxiliary_count"])
  coefficients = tuple(map(int, result["coefficients"]))
  position = 1 + count
  pairs = {}
  for first in range(count):
    for second in range(first + 1, count):
      pairs[first, second] = coefficients[position]
      position += 1
  return coefficients[1:1 + count], pairs


def test_p13_exact_arithmetic_state_boundary_has_four_parameters():
  payload = _load("p13_state1_arithmetic_boundary_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  linear, pairs = _pair_coefficients(payload)
  state = 12
  assert linear[state] == 30937
  expected = (
    tuple(1955 * (1 << bit) for bit in range(4))
    + tuple(-2816 * (1 << bit) for bit in range(4))
    + tuple(-3774 * weight for weight in (1, 2, 4, 4))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p13_exact_base_chart_depends_only_on_column_sum():
  payload = _load("p13_state1_column_sum_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  assert payload["provenance"]["base_chart_template"] == "column-sum"
  assert payload["provenance"]["exact_recovery"] == (
    "direct-rational-reconstruction"
  )
  _linear, pairs = _pair_coefficients(payload)
  groups = ((0, 1, 2, 3), (4, 5, 6, 7), (8, 9, 10, 11))
  classes = {}
  for first_group, first_variables in enumerate(groups):
    for second_group in range(first_group, len(groups)):
      second_variables = groups[second_group]
      for first_offset, first in enumerate(first_variables):
        for second_offset, second in enumerate(second_variables):
          if first >= second:
            continue
          key = first_group, second_group, first_offset + second_offset
          classes.setdefault(key, set()).add(pairs[first, second])
  assert all(len(values) == 1 for values in classes.values())


def test_p13_two_channels_are_exactly_minimal_with_arithmetic_boundary():
  one = json.loads(
    (LADDER / "p13_state1_arithmetic_boundary_channels1.json").read_text(
      encoding="utf-8"
    )
  )
  assert one["status"] == "infeasible"

  payload = _load(
    "p13_state1_arithmetic_boundary_channels2_normalized_leaf.json"
  )
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  assert payload["provenance"]["state_boundary_template"] == "arithmetic"
  assert payload["provenance"]["base_chart_template"] == "column-channels"
  assert payload["provenance"]["chart_channels"] == 2
  assert payload["provenance"]["exact_recovery"] == (
    "direct-rational-reconstruction"
  )
  assert max(map(abs, payload["result"]["coefficients"])) == 55000

  linear, pairs = _pair_coefficients(payload)
  state = 12
  boundary = tuple(pairs[index, state] for index in range(state))
  x_scale = Fraction(boundary[0], 1)
  y_scale = Fraction(boundary[4], 1)
  q_scale = Fraction(boundary[8], 1)
  assert boundary[:4] == tuple(x_scale * (1 << bit) for bit in range(4))
  assert boundary[4:8] == tuple(y_scale * (1 << bit) for bit in range(4))
  assert boundary[8:] == tuple(q_scale * weight for weight in (1, 2, 4, 4))
  assert linear[state] != 0
  assert linear[state] == 25 * 2200
  assert x_scale == -2 * 2200
  assert y_scale == 0
  assert q_scale == -2200

  groups = ((0, 1, 2, 3), (4, 5, 6, 7), (8, 9, 10, 11))
  classes = {}
  for first_group, first_variables in enumerate(groups):
    for second_group in range(first_group, len(groups)):
      second_variables = groups[second_group]
      for first_offset, first in enumerate(first_variables):
        for second_offset, second in enumerate(second_variables):
          if first >= second:
            continue
          key = first_group, second_group, first_offset + second_offset
          displacement = second_offset - first_offset
          classes.setdefault(key, []).append(
            (displacement, pairs[first, second])
          )
  for points in classes.values():
    if len(points) <= 2:
      continue
    first_displacement, first_value = points[0]
    second_displacement, second_value = points[1]
    slope = Fraction(
      second_value - first_value,
      second_displacement - first_displacement,
    )
    assert all(
      value == first_value + slope * (displacement - first_displacement)
      for displacement, value in points[2:]
    )


def test_p13_canonical_boundary_is_an_exact_exposure_certificate():
  payload = _load("p13_state1_canonical_x_channels2_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "canonical-x"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 12
  scale = 880
  assert linear[state] == (2 * 13 - 1) * scale
  expected = (
    tuple(-2 * scale * (1 << bit) for bit in range(4))
    + (0, 0, 0, 0)
    + tuple(-scale * weight for weight in (1, 2, 4, 4))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p13_fixed_state_cone_slice_has_a_small_primitive_boundary_ray():
  payload = _load("p13_state1_arithmetic_boundary_fixed_state_l1_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["objective"] == "state-l1"
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"
  assert provenance["fixed_state_source"] == (
    "p13_state1_arithmetic_boundary_leaf.json"
  )
  assert max(map(abs, payload["result"]["coefficients"])) == 784
  assert sum(value != 0 for value in payload["result"]["coefficients"]) == 83

  linear, pairs = _pair_coefficients(payload)
  state = 12
  scale = 4
  assert linear[state] == 137 * scale
  expected = (
    tuple(15 * scale * (1 << bit) for bit in range(4))
    + tuple(-6 * scale * (1 << bit) for bit in range(4))
    + tuple(-49 * scale * weight for weight in (1, 2, 4, 4))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p13_two_channel_slice_has_primitive_boundary_40_minus3_5_minus9():
  payload = _load(
    "p13_state1_arithmetic_boundary_channels2_fixed_state_l1_leaf.json"
  )
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["objective"] == "state-l1"
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2

  linear, pairs = _pair_coefficients(payload)
  state = 12
  scale = 1970
  parameters = (40, -3, 5, -9)
  assert linear[state] == scale * parameters[0]
  expected = (
    tuple(scale * parameters[1] * (1 << bit) for bit in range(4))
    + tuple(scale * parameters[2] * (1 << bit) for bit in range(4))
    + tuple(scale * parameters[3] * weight for weight in (1, 2, 4, 4))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_canonical_boundary_itself_does_not_transfer_to_p17():
  for channels in (2, 3, 5):
    payload = _load(f"p17_state1_canonical_x_channels{channels}.json")
    assert payload["status"] == "infeasible"
    assert payload["mip_status"] == 3
    assert payload["state_boundary_template"] == "canonical-x"
    assert payload["base_chart_template"] == "column-channels"
    assert payload["chart_channels"] == channels

  p19 = _load("p19_state1_canonical_x_channels2_deterministic.json")
  assert p19["status"] == "infeasible"
  assert p19["mip_status"] == 3
  assert p19["ray_fixed_states"] == 18


def test_two_channel_arithmetic_family_transfers_exactly_to_p17():
  payload = _load("p17_state1_arithmetic_boundary_channels2_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 14
  parameters = (122220321, -2775891, -78916089, 143544579)
  assert linear[state] == parameters[0]
  expected = (
    tuple(parameters[1] * (1 << bit) for bit in range(5))
    + tuple(parameters[2] * (1 << bit) for bit in range(5))
    + tuple(parameters[3] * weight for weight in (1, 2, 4, 8))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p17_fixed_state_slice_recovers_a_small_primitive_boundary():
  payload = _load(
    "p17_state1_arithmetic_boundary_channels2_fixed_state_l1_leaf.json"
  )
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["objective"] == "state-l1"
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"
  assert max(map(abs, payload["result"]["coefficients"])) == 4631
  assert sum(value != 0 for value in payload["result"]["coefficients"]) == 120

  linear, pairs = _pair_coefficients(payload)
  state = 14
  parameters = (311, -24, -139, 261)
  assert linear[state] == parameters[0]
  expected = (
    tuple(parameters[1] * (1 << bit) for bit in range(5))
    + tuple(parameters[2] * (1 << bit) for bit in range(5))
    + tuple(parameters[3] * weight for weight in (1, 2, 4, 8))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_two_channel_arithmetic_family_transfers_exactly_to_p19():
  payload = _load("p19_state1_arithmetic_boundary_channels2_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 15
  parameters = (-97967, 16453, 23816, 7381)
  assert linear[state] == parameters[0]
  expected = (
    tuple(parameters[1] * (1 << bit) for bit in range(5))
    + tuple(parameters[2] * (1 << bit) for bit in range(5))
    + tuple(parameters[3] * weight for weight in (1, 2, 4, 8, 2))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p19_fixed_state_slice_recovers_a_small_primitive_boundary():
  payload = _load(
    "p19_state1_arithmetic_boundary_channels2_fixed_state_l1_leaf.json"
  )
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["objective"] == "state-l1"
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 15
  scale = 199
  parameters = (-3000, 359, 641, 128)
  assert linear[state] == scale * parameters[0]
  expected = (
    tuple(scale * parameters[1] * (1 << bit) for bit in range(5))
    + tuple(scale * parameters[2] * (1 << bit) for bit in range(5))
    + tuple(
      scale * parameters[3] * weight for weight in (1, 2, 4, 8, 2)
    )
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p19_complete_l1_slice_has_small_exact_coefficients():
  payload = _load(
    "p19_state1_arithmetic_boundary_channels2_fixed_state_total_l1_leaf.json"
  )
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["objective"] == "l1"
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"
  coefficients = payload["result"]["coefficients"]
  assert max(map(abs, coefficients)) == 1366
  assert sum(value != 0 for value in coefficients) == 135

  linear, pairs = _pair_coefficients(payload)
  state = 15
  parameters = (-231, 29, 48, 53)
  assert linear[state] == parameters[0]
  expected = (
    tuple(parameters[1] * (1 << bit) for bit in range(5))
    + tuple(parameters[2] * (1 << bit) for bit in range(5))
    + tuple(parameters[3] * weight for weight in (1, 2, 4, 8, 2))
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_two_channel_arithmetic_family_transfers_exactly_to_p23():
  payload = _load("p23_state1_arithmetic_boundary_channels2_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 15
  scale = 13163
  parameters = (-66, -1, 7, 1)
  assert linear[state] == scale * parameters[0]
  expected = (
    tuple(scale * parameters[1] * (1 << bit) for bit in range(5))
    + tuple(scale * parameters[2] * (1 << bit) for bit in range(5))
    + tuple(
      scale * parameters[3] * weight for weight in (1, 2, 4, 8, 6)
    )
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_arithmetic_boundary_transfers_to_p23_without_recovery_fallback():
  payload = _load("p23_state1_arithmetic_boundary_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  assert payload["provenance"]["state_boundary_template"] == "arithmetic"
  assert payload["provenance"]["exact_recovery"] == (
    "direct-rational-reconstruction"
  )
  linear, pairs = _pair_coefficients(payload)
  state = 15
  expected = (
    tuple(-7106 * (1 << bit) for bit in range(5))
    + tuple(13832 * (1 << bit) for bit in range(5))
    + tuple(12236 * weight for weight in (1, 2, 4, 8, 6))
  )
  assert linear[state] == -125286
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p23_fixed_state_cone_slice_eliminates_the_quotient_boundary():
  payload = _load("p23_state1_arithmetic_boundary_fixed_state_l1_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["objective"] == "state-l1"
  assert provenance["state_boundary_template"] == "arithmetic"
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"
  assert provenance["fixed_state_source"] == (
    "p23_state1_arithmetic_boundary_leaf.json"
  )

  linear, pairs = _pair_coefficients(payload)
  state = 15
  scale = 342
  assert linear[state] == -133 * scale
  expected = (
    tuple(-scale * (1 << bit) for bit in range(5))
    + tuple(14 * scale * (1 << bit) for bit in range(5))
    + (0, 0, 0, 0, 0)
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_p23_primitive_boundary_ray_transfers_exactly_to_p13():
  payload = _load("p13_state1_p23_boundary_ray_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "ray"
  assert provenance["boundary_ratio"] == [-133, -1, 14, 0]
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"

  linear, pairs = _pair_coefficients(payload)
  state = 12
  scale = -12
  assert linear[state] == -133 * scale
  expected = (
    tuple(-scale * (1 << bit) for bit in range(4))
    + tuple(14 * scale * (1 << bit) for bit in range(4))
    + (0, 0, 0, 0)
  )
  assert tuple(pairs[index, state] for index in range(state)) == expected


def test_shared_boundary_ray_intersects_two_channel_family_at_p13():
  payload = _load("p13_state1_p23_boundary_ray_channels2_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "ray"
  assert provenance["boundary_ratio"] == [-133, -1, 14, 0]
  assert provenance["base_chart_template"] == "column-channels"
  assert provenance["chart_channels"] == 2
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"


def test_deterministic_ray_labels_remove_the_p13_binary_search():
  payload = _load(
    "p13_state1_p23_boundary_ray_channels2_deterministic.json"
  )
  assert payload["status"] == "sat"
  assert payload["exact_recovery"] == "direct-rational-reconstruction"
  assert payload["ray_fixed_states"] == 12
  assert payload["node_count"] == 1.0
  assert payload["runtime"] < 5.0


def test_common_boundary_search_control_candidate_exactifies():
  candidate = _load("common_boundary_p13_control.json")
  assert candidate["status"] == "candidate"
  assert candidate["achieved_margin"] > 0
  assert candidate["boundary_candidate"] == [21, -5, -8, 17]

  payload = _load("p13_state1_common_control_boundary_ray_leaf.json")
  valid, message = verify_modular_quotient_leaf_certificate(payload)
  assert valid, message
  provenance = payload["provenance"]
  assert provenance["state_boundary_template"] == "ray"
  assert provenance["boundary_ratio"] == [21, -5, -8, 17]
  assert provenance["exact_recovery"] == "direct-rational-reconstruction"
  assert max(map(abs, payload["result"]["coefficients"])) == 388


def test_clean_boundary_vertices_do_not_transfer_uniformly():
  for name in (
    "p17_state1_p23_boundary_ray_deterministic.json",
    "p19_state1_p23_boundary_ray_deterministic.json",
    "p17_state1_p23_boundary_ray_channels2_deterministic.json",
    "p13_state1_p17_boundary_ray_channels2_deterministic.json",
    "p13_state1_p19_boundary_ray_channels2.json",
    "p17_state1_p19_boundary_ray_channels2.json",
    "p17_state1_p13_min_boundary_ray_channels2.json",
    "p19_state1_p13_min_boundary_ray_channels2.json",
    "p13_state1_p19_total_l1_boundary_ray_channels2.json",
    "p17_state1_p19_total_l1_boundary_ray_channels2.json",
  ):
    payload = _load(name)
    assert payload["status"] == "infeasible"
    assert payload["mip_status"] == 3
    assert payload["node_count"] == 1.0


def test_plain_column_sum_chart_fails_at_p17_and_p19():
  for modulus in (17, 19):
    payload = _load(f"p{modulus}_state1_column_sum.json")
    assert payload["status"] == "infeasible"
    assert payload["mip_status"] == 3
    assert payload["base_chart_template"] == "column-sum"


def test_recovery_fallback_is_not_counted_as_p19_arithmetic_structure():
  payload = _load("p19_state1_arithmetic_boundary.json")
  assert payload["status"] == "sat"
  assert payload["verification"] == "exact exhaustive global verification passed"
  assert payload["exact_recovery"] == (
    "unrestricted-fixed-witness-fallback"
  )
