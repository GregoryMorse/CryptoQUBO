from scripts.export_modular_cache_certificate import export_cache_certificate
from scripts.search_complement_modular_qubo import ComplementInvariantCegar


def test_exported_cache_leaf_is_a_complete_polisher_codebook():
  payload = export_cache_certificate(23, 1)
  assert payload["status"] == "sat"
  # The catalog is an improving frontier, not a permanently fixed coefficient
  # vector.  The original max-Q=7 certificate has already been improved to 4.
  assert payload["coefficient_metrics"]["maximum_absolute"] <= 7
  solver = ComplementInvariantCegar(
    payload["modulus"],
    payload["left_basis"],
    payload["right_basis"],
    target=payload["target"],
    materialize_features=False,
  )
  codebook = solver.complete_codebook(payload["selected_options"])
  assert set(codebook) == set(solver.problem.semantic_groups())
