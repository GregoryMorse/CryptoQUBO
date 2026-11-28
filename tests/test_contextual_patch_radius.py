import pytest

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from sat_qubo.modular_qubo import (
  find_balanced_coordinate_flip_trade,
  find_balanced_coordinate_flip_trades,
)
from scripts.analyze_contextual_patch_radius import (
  FixedZeroFieldSystem,
  _base_codebook,
  _catalog_codebook,
  recognized_trade,
  semantic_orbits,
)
from scripts.analyze_fixed_codebook_farkas_circuits import (
  discover_missing_circuit,
)
from scripts.search_contextual_codebook_hamming_ball import search
from scripts.scan_balanced_coordinate_flip_trades import scan


def test_p37_four_orbit_contextual_patch_has_exact_integer_certificate():
  entry = load_modular_cache()[(37, 1, False)]
  problem = ExistentialModularMultiplicationProblem(
    37, 1, tuple(entry[2]), tuple(entry[3])
  )
  base = _base_codebook(
    problem,
    "complement_reverse_lexicographic",
    "complement_reverse_lexicographic",
  )
  kind, trade = recognized_trade(problem, base)
  assert kind == "cancelling_two_cycles"
  assert trade is not None

  catalog = _catalog_codebook(problem, entry)
  patched = dict(base)
  chosen_orbits = (
    ((9, 33), (28, 4)),
    ((11, 27), (26, 10)),
    ((12, 34), (25, 3)),
    ((17, 24), (20, 13)),
  )
  for orbit in chosen_orbits:
    for semantic in orbit:
      patched[semantic] = catalog[semantic]

  system = FixedZeroFieldSystem(problem)
  solved = system.solve(patched)
  assert solved.success
  certificate = system.exact_integer_certificate(patched, solved.x)
  assert certificate is not None
  assert certificate["selected_energy_values"] == [0]
  assert certificate["minimum_valid_energy"] == 0
  assert certificate["minimum_invalid_energy"] >= 1
  assert certificate["exactly_verified_quotient_rows"] == 2048
  assert recognized_trade(problem, patched) == (None, None)


def test_contextual_hamming_ball_counts_the_base_at_radius_zero():
  result = search(41, 0)
  assert result["radius_candidate_counts"] == [1]
  assert result["completed_infeasible_radii"] == [0]
  assert result["candidates_tested"] == 1
  assert not result["feasible"]


def test_p41_missing_six_row_balanced_coordinate_flip_is_recognized():
  entry = load_modular_cache()[(41, 1, False)]
  problem = ExistentialModularMultiplicationProblem(
    41, 1, tuple(entry[2]), tuple(entry[3])
  )
  base = _base_codebook(
    problem,
    "complement_reverse_lexicographic",
    "complement_reverse_lexicographic",
  )
  catalog = _catalog_codebook(problem, entry)
  mismatch_orbits = semantic_orbits({
    semantic for semantic in base if base[semantic] != catalog[semantic]
  }, 41)
  candidate = dict(base)
  for orbit_index in (2, 6, 10):
    for semantic in mismatch_orbits[orbit_index]:
      candidate[semantic] = catalog[semantic]

  assert recognized_trade(
    problem, candidate, include_balanced_coordinate_flip=False
  ) == (None, None)
  trade = find_balanced_coordinate_flip_trade(problem, candidate)
  assert trade is not None
  batch = find_balanced_coordinate_flip_trades(
    problem, candidate, maximum=4
  )
  assert batch
  assert batch[0] == trade
  assert len(batch) <= 4
  assert len(trade.zero_rows) == len(trade.invalid_rows) == 6
  differences = {
    tuple(index for index, (zero, invalid) in enumerate(zip(zero_row, invalid_row))
          if zero != invalid)
    for zero_row, invalid_row in zip(trade.zero_rows, trade.invalid_rows)
  }
  assert len(differences) == 1
  assert len(next(iter(differences))) == 1


def test_p41_exact_missing_circuit_shrinks_to_six_by_six_unit_trade():
  record, _certificate, _problem = discover_missing_circuit(41)
  assert record["trade_free_catalog_mixture_radius"] == 3
  assert record["shrunk_zero_support"] == 6
  assert record["certificate"]["lower_support"] == 6
  assert record["certificate"]["contradiction"] == [6, 1]
  assert record["certificate"]["unit_equal_moment_trade"]


def test_balanced_coordinate_flip_family_recurs_but_is_not_universal():
  result = scan((37, 41, 49))
  assert result["found_moduli"] == [41, 49]
  assert result["not_found_moduli"] == [37]


def test_p83_reverse_lexicographic_codebook_has_half_size_four_trade():
  basis = (1, 1, 1, 2, 3, 5, 10, 20, 40)
  problem = ExistentialModularMultiplicationProblem(83, 1, basis, basis)
  codebook = _base_codebook(
    problem,
    "complement_reverse_lexicographic",
    "complement_reverse_lexicographic",
  )
  trade = find_balanced_coordinate_flip_trade(
    problem, codebook, half_sizes=(4,)
  )
  assert trade is not None
  assert len(trade.zero_rows) == len(trade.invalid_rows) == 8

  partial = {
    problem.residues(row): row for row in trade.zero_rows
  }
  with pytest.raises(ValueError, match="every valid semantic pair"):
    find_balanced_coordinate_flip_trade(
      problem, partial, half_sizes=(4,)
    )
  partial_trade = find_balanced_coordinate_flip_trade(
    problem, partial, half_sizes=(4,), require_complete=False
  )
  assert partial_trade is not None
  assert len(partial_trade.zero_rows) == 8
