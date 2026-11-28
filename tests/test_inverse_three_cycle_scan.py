import json

from scripts.scan_inverse_three_cycle_circuits import find_three_cycle_circuit


def test_p31_inverse_three_cycle_template_is_recovered_exactly():
  result = find_three_cycle_circuit(31)
  assert result is not None
  assert result["cycles"] == ((2, 22, 6), (10, 14, 30))
  assert result["forbidden_count"] == 22
  assert result["allowed_count"] == 42
  assert result["zero_moments_verified"] is True
  assert result["all_lower_rows_invalid"] is True


def test_p17_and_p31_share_the_canonical_nonlinear_predicate():
  p17 = find_three_cycle_circuit(17)
  p31 = find_three_cycle_circuit(31)
  assert p17 is not None and p31 is not None
  assert p17["predicate_canonical"] == p31["predicate_canonical"]
  assert p17["predicate_sha256"] == p31["predicate_sha256"]


def test_known_p17_one_state_leaf_satisfies_the_higher_template():
  circuit = find_three_cycle_circuit(17)
  assert circuit is not None
  with open(
      "research_results/linear_leaf/state_ladder/p17_state1.json",
      encoding="utf-8",
  ) as stream:
    certificate = json.load(stream)
  colors = {
    (int(x), int(y)): int(color)
    for x, y, color in certificate["color_witnesses"]
  }
  mask = sum(
    colors[int(row["x"]), int(row["y"])] << index
    for index, row in enumerate(circuit["upper_rows"])
  )
  assert mask not in circuit["forbidden_colorings"]
