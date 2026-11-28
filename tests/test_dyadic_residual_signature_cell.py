import json
from pathlib import Path

from scripts.synthesize_dyadic_residual_signature_cell import (
  SIGNAL_NAMES, _states, _truth_words,
)
from scripts.search_joint_dyadic_vector_cell import (
  exact_cell_separator, verify_cell,
)
from scripts.search_residual_vector_cell_closure import (
  _gfp_basis, _gfp_extended_rank,
)
from scripts.search_shared_vector4_residual_benders import _cut_orbit
from scripts.search_residual_latent_codebook import _instance, _legacy_to_global
from compiler.atom_qubo import qubo_features
from compiler.global_exposure_qubo import (
  FixedWitnessQubo, verify_fixed_witness_qubo,
)


SPARSE_RESIDUAL_CODE = 18355727491569205888


def test_three_and_factorization_matches_sparse_residual():
  observed = sum(_states(word)[8] << word for word in range(64))
  assert observed == SPARSE_RESIDUAL_CODE


def test_signature_specific_nine_output_cell_is_exact():
  states = tuple(_states(word) for word in range(64))
  names = ("h01", "h03", "g0", "h05", "g2", "h02", "c4", "residual", "cf")
  subset = tuple(SIGNAL_NAMES.index(name) for name in names)
  truth_words = _truth_words(states, subset)
  coefficients = exact_cell_separator(truth_words, 6, len(subset))
  assert coefficients is not None
  verify_cell(truth_words, coefficients, 6, len(subset))


def test_packed_gf5_rank_matches_scalar_elimination():
  columns = [
    0xAAAAAAAAAAAAAAAA,
    0xCCCCCCCCCCCCCCCC,
    0xF0F0F0F0F0F0F0F0,
    0x8888888888888888,
  ]
  fixed = _gfp_basis(columns[:2], 5)
  assert sum(value is not None for value in fixed) == 2
  assert _gfp_extended_rank(fixed, columns[2:], 5) == 4
  assert _gfp_extended_rank(fixed, [columns[0], columns[2]], 5) == 3


def test_recovered_fully_coupled_vector4_gadgets_are_exact():
  path = (Path(__file__).resolve().parents[1] / "sat_qubo" / "data"
          / "qubo_vector4x2_coupled_gadgets.json")
  payload = json.loads(path.read_text(encoding="utf-8"))
  assert payload["cell_count"] == 15
  for cell in payload["cells"]:
    verify_cell(cell["truth_words"], cell["coefficient_vector"], 4, 2)
  best = min(
    (cell["maximum_absolute_coefficient"], cell["nnz"])
    for cell in payload["cells"]
  )
  assert best == (2, 8)


def test_local_farkas_cut_orbits_preserve_shape_and_deduplicate():
  patterns = (0, 1, 3, 7, 15)
  words = (0, 1, 2, 3, 1)
  none = set(_cut_orbit(patterns, words, "none"))
  input_swap = set(_cut_orbit(patterns, words, "input-swap"))
  full = set(_cut_orbit(patterns, words, "full"))
  assert none == {tuple(sorted(zip(patterns, words)))}
  assert none <= input_swap <= full
  assert len(input_swap) <= 48
  assert len(full) <= 192
  assert all(len(key) == len(patterns) for key in full)


def test_promoted_r10_residual_codebooks_are_exact():
  root = Path(__file__).resolve().parents[1]
  target = (root / "research_results" / "dyadic_quotient_module_20260818"
            / "r10_i9_residual_capture" / "root_17_second_0_residual.json")
  _residual, predicate, _known = _instance(target)
  path = root / "sat_qubo" / "data" / "qubo_dyadic_r10_residual_codebooks.json"
  payload = json.loads(path.read_text(encoding="utf-8"))
  assert set(payload["best_by_auxiliary_count"]) == {"3", "4", "5", "6", "7"}
  best = payload["best_by_auxiliary_count"]["3"]
  assert best["total_r10_variables"] == 28
  assert best["maximum_absolute_coefficient"] == 7
  for record in payload["records"]:
    auxiliary_count = record["auxiliary_count"]
    columns = tuple(
      tuple((int(mask) >> row) & 1 for row in range(1 << 7))
      for mask in record["auxiliary_truth_masks"]
    )
    encoding = FixedWitnessQubo(
      "sat", 7, auxiliary_count,
      tuple(record["coefficient_vector"]), columns,
      0, 0, 0.0, "catalog test",
    )
    assert verify_fixed_witness_qubo(predicate, encoding)[0]


def test_legacy_residual_coefficient_order_conversion():
  n, auxiliary_count = 3, 2
  width = n + auxiliary_count
  legacy = tuple(range(1, width * (width + 1) // 2 + 2))
  converted = _legacy_to_global(legacy, n, auxiliary_count)
  for mask in range(1 << width):
    bits = tuple((mask >> (width - 1 - index)) & 1 for index in range(width))
    original, auxiliary = bits[:n], bits[n:]
    position = 0
    energy = sum(legacy[position + i] * original[i] for i in range(n))
    position += n
    for first in range(n):
      for second in range(first + 1, n):
        energy += legacy[position] * original[first] * original[second]
        position += 1
    for sub in auxiliary:
      for bit in original:
        energy += legacy[position] * sub * bit
        position += 1
    for index, sub in enumerate(auxiliary):
      energy += legacy[position + index] * sub
    position += auxiliary_count
    for first in range(auxiliary_count):
      for second in range(first + 1, auxiliary_count):
        energy += legacy[position] * auxiliary[first] * auxiliary[second]
        position += 1
    energy += legacy[position]
    assert energy == sum(
      coefficient * feature
      for coefficient, feature in zip(converted, qubo_features(bits))
    )
