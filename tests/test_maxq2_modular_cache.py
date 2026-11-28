import json
from pathlib import Path

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import (
  direct_power_of_two_unit_product_qubo_q2,
  ExistentialModularMultiplicationProblem,
  verify_existential_modular_multiplication_qubo,
)
from scripts.generate_qubo_mod_maxq2_cache import (
  DEFAULT_OUTPUT,
  candidate_score,
  collect_candidates,
  generate,
  prime_power,
  unit_leaf_information_bound,
  unit_residues,
  verify_candidate,
)


def test_maxq2_priority_prefers_shared_radix_before_sparsity():
  symmetric = {
    "left_basis": (1, 2), "right_basis": (2, 1),
    "coefficients": (2, 2, 2), "source": "symmetric",
  }
  asymmetric_sparse = {
    "left_basis": (1, 2), "right_basis": (1, 3),
    "coefficients": (2, 0, 0), "source": "asymmetric",
  }
  assert candidate_score(symmetric) < candidate_score(asymmetric_sparse)


def test_standalone_tree_certificate_is_an_explicit_candidate(tmp_path):
  source = (
    Path("research_results/maxq2_tournament/")
    / "gap_tree_n2_to_n23_20260814_v3_shard_22/certificates/"
    / "d50650d0bfcbf9c93b30.json"
  )
  grouped = collect_candidates(
    active_cache=Path("sat_qubo/data/qubo_mod_n_eq_k.json"),
    research_root=tmp_path / "missing-research",
    candidate_paths=[source],
  )
  assert any(
    candidate["source"] == source.as_posix()
    for candidate in grouped[17]
  )


def test_maxq2_catalog_is_deterministic(tmp_path):
  generated = tmp_path / DEFAULT_OUTPUT.name
  generate(generated)
  assert generated.read_bytes() == DEFAULT_OUTPUT.read_bytes()
  assert generated.with_suffix(".txt").read_bytes() == (
    DEFAULT_OUTPUT.with_suffix(".txt").read_bytes()
  )


def test_maxq2_catalog_scope_and_certificates():
  payload = json.loads(DEFAULT_OUTPUT.read_text(encoding="utf-8"))
  entries = load_modular_cache(DEFAULT_OUTPUT)
  assert payload["scope"]["maximum_absolute_coefficient"] == 2
  assert entries
  for (modulus, target, square), entry in entries.items():
    assert target == 1
    assert not square
    assert not entry[7]
    assert max(map(abs, entry[6]), default=0) <= 2
    required = unit_residues(modulus)
    assert required <= set(_subset_residues(modulus, entry[2]))
    assert required <= set(_subset_residues(modulus, entry[3]))
    problem = ExistentialModularMultiplicationProblem(
      modulus, 1, entry[2], entry[3], _coverage_proved=True
    )
    if modulus in (512, 1024, 2048):
      # The best finite certificate need not equal the fallback compiler's
      # output. Replay its registered source/core/COPY/offset proof instead.
      verified=verify_candidate(dict(modulus=modulus,target=1,left_basis=entry[2],right_basis=entry[3],
          coefficients=entry[6],source='published-strict-catalog-regression'))
      assert verified==entry
      continue
    if modulus==81:
      # This new21-port leaf must use the bounded-memory full-cube oracle,
      # not a2^21 Python loop repeatedly traversing all231 coefficients.
      verified=verify_candidate(dict(modulus=81,target=1,left_basis=entry[2],right_basis=entry[3],
          coefficients=entry[6],source='registered-ternary81-scope-control',
          verification_method='finite-ternary-gauge-two-port-composition'))
      assert verified==entry
      continue
    valid, message, _witnesses = (
      verify_existential_modular_multiplication_qubo(
        problem, entry[6], 0
      )
    )
    assert valid, message


def _subset_residues(modulus, basis):
  residues = {0}
  for weight in basis:
    residues |= {(value + weight) % modulus for value in tuple(residues)}
  return residues


def test_maxq2_catalog_retains_known_frontier():
  payload = json.loads(DEFAULT_OUTPUT.read_text(encoding="utf-8"))
  entries = load_modular_cache(DEFAULT_OUTPUT)
  assert {key[0] for key in entries} >= {
    2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 27, 32, 64, 128,
    81, 256, 512, 1024, 2048,
  }
  assert sum(entries[(128, 1, False)][:2]) == 15
  assert sum(entries[(23, 1, False)][:2]) == 15
  assert sum(entries[(256, 1, False)][:2]) == 18
  assert sum(entries[(512, 1, False)][:2]) == 22
  assert sum(entries[(1024, 1, False)][:2]) <= 26
  assert sum(entries[(2048, 1, False)][:2]) <= 32
  assert sum(entries[(81, 1, False)][:2]) == 21
  assert unit_leaf_information_bound(9) == 6
  row9 = next(
    row for row in payload["entries"] if row["modulus"] == 9
  )
  assert row9["quality"]["extra_variables"] == 0
  ledger=payload['coverage_ledger']
  assert ledger['covered_moduli']==sorted(key[0] for key in entries)
  assert ledger['missing_moduli']==sorted(set(ledger['production_prime_power_k1_relations'])-set(ledger['covered_moduli']))


def test_mutated_large_counted_candidate_cannot_bypass_full_registered_proof():
  import pytest
  from scripts.generate_qubo_mod_maxq2_cache import REGISTERED_COUNTED_PROOFS,ROOT
  entry=json.loads((ROOT/REGISTERED_COUNTED_PROOFS[2048][0]).read_text())['best_certificate']
  q=list(entry['coefficients']);q[0]+=1
  with pytest.raises(ValueError):
    verify_candidate(dict(modulus=2048,target=1,left_basis=entry['left_basis'],right_basis=entry['right_basis'],
        coefficients=q,source='mutated',verification_method='registered-counted-offset-proof'))


def test_candidate_coefficients_are_not_silently_truncated_to_integers():
  import pytest
  entry=load_modular_cache(DEFAULT_OUTPUT)[2,1,False]
  q=list(entry[6]);q[0]+=.1
  with pytest.raises(ValueError,match='exact integer'):
    verify_candidate(dict(modulus=2,target=1,left_basis=entry[2],right_basis=entry[3],coefficients=q,source='noninteger'))
