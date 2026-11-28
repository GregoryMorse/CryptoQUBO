"""Compare the offline excitation audit with direct energy evaluation."""

from itertools import combinations

import pytest

dimod = pytest.importorskip("dimod")
pytest.importorskip("dwave.system")
pytest.importorskip("minorminer")

from scripts.replay_dwave_crt_witness_margins import (
  chain_cut_lines,
  logical_neighborhood,
)


def excited(model, sample, picked):
  flipped = {u: -s if u in picked else s for u, s in sample.items()}
  return model.energy(flipped) - model.energy(sample)


def test_logical_neighborhood_with_signed_terms_and_ties():
  model = dimod.BinaryQuadraticModel(
    {0: 1, 1: -2, 2: 0}, {(0, 1): 0.5, (1, 2): 0.5}, 1, dimod.SPIN,
  )
  sample = {0: 1, 1: 1, 2: -1}
  energies = [excited(model, sample, subset)
              for size in (1, 2) for subset in combinations(sample, size)]
  actual = logical_neighborhood(model, sample)
  for label, fn in (("negative", lambda x: x < 0), ("zero", lambda x: x == 0),
                    ("positive", lambda x: x > 0)):
    assert actual["flip_counts"][label] == sum(map(fn, energies))
  assert actual["minimum_positive_energy"] == min(e for e in energies if e > 0)


def test_all_chain_subset_costs_and_chain_strength_threshold():
  embedding = {"a": [0, 1, 2], "b": [3, 4], "c": [5]}
  sample = {0: 1, 1: 1, 2: 1, 3: -1, 4: -1, 5: 1}

  def physical(strength):
    return dimod.BinaryQuadraticModel(
      {0: 1, 1: 0, 2: -0.5, 3: 0, 4: 0.25, 5: 1.25},
      {(0, 1): -strength, (1, 2): -strength, (3, 4): -strength,
       (2, 3): 3, (0, 4): -1, (1, 5): 2}, 0, dimod.SPIN,
    )

  cuts = chain_cut_lines(physical(1), embedding, sample)
  assert len(cuts) == 8
  threshold = max((1 - intercept) / slope for intercept, slope in cuts)
  for strength in (0.25, 1, 3, threshold):
    model = physical(strength)
    energies = [excited(model, sample, picked) for chain in embedding.values()
                for size in range(1, len(chain))
                for picked in combinations(chain, size)]
    assert [b + a * strength for b, a in cuts] == energies
  assert min(b + a * threshold for b, a in cuts) == 1
