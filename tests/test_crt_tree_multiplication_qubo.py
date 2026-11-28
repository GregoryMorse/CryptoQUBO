import itertools

import pytest

from compiler.crt_tree_multiplication_qubo import (
  build_crt_tree_multiplication_qubo,
  plan_crt_tree_multiplication,
)


@pytest.mark.parametrize("reduction", ["coordinate", "tree"])
@pytest.mark.parametrize("leaf_encoding", ["partial_products", "wallace"])
def test_general_crt_construction_exhaustive_witnesses(reduction, leaf_encoding):
  encoding = build_crt_tree_multiplication_qubo(
    2,
    2,
    reduction=reduction,
    leaf_encoding=leaf_encoding,
  )
  assert len(encoding.qubo.variables) == encoding.plan.estimated_variables
  for first in range(4):
    for second in range(4):
      assert encoding.verify_witness(first, second) == (True, "verified")


@pytest.mark.parametrize("reduction", ["coordinate", "tree"])
def test_fixed_target_crt_construction(reduction):
  encoding = build_crt_tree_multiplication_qubo(
    3, 3, target=15, reduction=reduction
  )
  for first, second in ((3, 5), (5, 3)):
    assert encoding.verify_witness(first, second) == (True, "verified")
  with pytest.raises(ValueError, match="fixed target"):
    encoding.witness(1, 1)
  assert set(encoding.components) == {"reconstruction", "leaf_multiplication"}
  for first, second in ((3, 5), (5, 3)):
    witness = encoding.witness(first, second)
    assert encoding.qubo.energy(witness) == sum(
      component.energy(witness) for component in encoding.components.values()
    )
    assert all(
      component.energy(witness) == 0
      for component in encoding.components.values()
    )


@pytest.mark.parametrize("target", [0, 1])
def test_one_bit_fixed_target_projected_zero_set(target):
  encoding = build_crt_tree_multiplication_qubo(1, 1, target=target)
  best = {(first, second): None for first in range(2) for second in range(2)}
  for values in itertools.product((0, 1), repeat=len(encoding.qubo.variables)):
    semantic = values[0], values[1]
    energy = encoding.qubo.energy(values)
    assert energy == sum(
      component.energy(values) for component in encoding.components.values()
    )
    previous = best[semantic]
    best[semantic] = energy if previous is None else min(previous, energy)
  assert {
    semantic for semantic, energy in best.items() if energy == 0
  } == {
    (first, second)
    for first in range(2)
    for second in range(2)
    if first * second == target
  }


def test_coordinate_mode_beats_tree_and_wallace_at_scale():
  coordinate = plan_crt_tree_multiplication(128, 128, target=(1 << 255) + 1)
  tree = plan_crt_tree_multiplication(
    128, 128, target=(1 << 255) + 1, reduction="tree"
  )
  wallace = plan_crt_tree_multiplication(
    128, 128, target=(1 << 255) + 1, leaf_encoding="wallace"
  )
  assert coordinate.crt_product > coordinate.coverage_limit
  assert coordinate.estimated_variables < tree.estimated_variables
  assert coordinate.estimated_variables < wallace.estimated_variables


def test_published_large_plans_are_stable():
  fixed = plan_crt_tree_multiplication(
    2048, 2048, target=(1 << 4095) + 1
  )
  general = plan_crt_tree_multiplication(2048, 2048)
  assert fixed.estimated_variables == 63039
  assert general.estimated_variables == 71477
  assert len(fixed.primes) == 419
  assert fixed.leaf_bits == 12


def test_plan_rejects_unknown_modes():
  with pytest.raises(ValueError, match="reduction"):
    plan_crt_tree_multiplication(2, reduction="flat")
  with pytest.raises(ValueError, match="leaf_encoding"):
    plan_crt_tree_multiplication(2, leaf_encoding="magic")
