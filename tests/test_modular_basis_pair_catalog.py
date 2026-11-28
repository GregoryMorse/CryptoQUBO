import itertools
import json

import numpy as np

from scripts.polish_cached_modular_leaf import (
  input_certificate_sources,
  lifted_qubo_features,
  lifted_relation_rows,
)


def test_polisher_loads_weighted_transducer_certificate(tmp_path):
  path = tmp_path / "weighted.json"
  path.write_text(json.dumps({
    "format": "cryptoqubo.weighted-transducer-leaf.v1",
    "modulus": 5,
    "target": 1,
    "auxiliary_bits": 0,
    "records": [{
      "status": "sat",
      "left_decoder": {"basis": [1, 2, 2]},
      "right_decoder": {"basis": [1, 2, 2]},
      "coefficients": [99],
      "modular_coefficients": [1, -2, 0],
    }],
  }), encoding="utf-8")
  sources = input_certificate_sources(path)
  assert len(sources) == 1
  assert sources[0]["modulus"] == 5
  assert sources[0]["coefficients"] == [1, -2, 0]
  assert sources[0]["max_abs_coefficient"] == 2

from scripts.merge_modular_basis_pair_catalog import (
  canonical_product_target,
  scaled_basis,
)
from scripts.scan_modular_basis_pair_catalog import (
  certificate_within_bound,
  complement_invariant_equalities,
  direct_prime_zero_coefficients,
  pair_iterator,
  parse_basis_list,
  qubo_features,
  relation_rows,
  square_output_bases,
  verify,
  uniform_basis_width,
)


def test_normalized_certificate_bound_is_checked_after_rationalization():
  # 1/2 and 1/3 rationalize to integer coefficients (3,2); a bounded scan
  # with B=2 must not mistake that scaled certificate for an in-box LP hit.
  from scripts.scan_modular_basis_pair_catalog import rationalize

  coefficients = rationalize(__import__("numpy").array([0.5, 1 / 3]))
  assert coefficients == [3, 2]
  assert not certificate_within_bound(coefficients, 2)
  assert certificate_within_bound(coefficients, 3)


def subset_residues(modulus, basis):
  return {
    sum(bit * weight for bit, weight in zip(bits, basis)) % modulus
    for bits in itertools.product((0, 1), repeat=len(basis))
  }


def test_near_dyadic_ranking_recovers_the_p47_pattern():
  from scripts.generate_geometric_radix_shortlist import (
    geometric_radix_shortlist,
  )

  known = (1, 1, 1, 3, 6, 12, 23)
  assert known in geometric_radix_shortlist(47, 7, 4, exact_sum=True)


def test_quotient_remainder_radix_constructor_recovers_structural_family():
  from scripts.generate_geometric_radix_shortlist import (
    quotient_remainder_radices,
  )

  assert (1, 1, 3, 6, 12) in quotient_remainder_radices(23, 5)
  assert (1, 1, 1, 3, 6, 12, 23) in quotient_remainder_radices(47, 7)
  candidates = quotient_remainder_radices(53, 7)
  assert (1, 1, 3, 6, 6, 12, 24) in candidates
  assert (1, 1, 1, 4, 8, 16, 22) in candidates


def test_quotient_remainder_seeds_can_precede_generic_geometric_order():
  from scripts.generate_geometric_radix_shortlist import (
    geometric_radix_shortlist,
    quotient_remainder_radices,
  )

  expected = quotient_remainder_radices(47, 7)[0]
  assert geometric_radix_shortlist(
    47, 7, 1, exact_sum=True, prioritize_quotient_remainder=True
  ) == [expected]


def test_p47_certificate_is_complement_invariant():
  import numpy as np
  from sat_qubo.modular_cache import load_modular_cache

  entry = load_modular_cache()[(47, 1, False)]
  coefficients = np.asarray(entry[6], dtype=np.float64)
  variable_count = len(entry[2]) + len(entry[3])
  assert np.array_equal(
    complement_invariant_equalities(variable_count) @ coefficients,
    np.zeros(variable_count),
  )


def test_basis_family_scope_is_explicit_and_complete_at_p5():
  complete = parse_basis_list(None, 5, 3, "complete-all", (0, 1))
  boundary = parse_basis_list(None, 5, 3, "boundary", (0, 1))

  assert len(complete) == 5
  assert set(boundary) == {(1, 1, 2), (1, 1, 3), (1, 2, 2)}
  assert all(subset_residues(5, basis) == set(range(5)) for basis in complete)


def test_product_modular_cover_includes_wrapped_partial_support_bases():
  modulus = 32
  target = 2
  support = {
    residue for residue in range(modulus)
    if target % __import__("math").gcd(residue, modulus) == 0
  }
  bases = parse_basis_list(
    None, modulus, 5, "modular-cover", (0, 1), support
  )

  assert len(bases) == 1520
  # This is the wrapped basis used by the cached minimum-variable k=2 leaf;
  # a full-residue, non-wrapping enumeration cannot produce it.
  assert (5, 8, 10, 16, 20) in bases
  assert all(support <= subset_residues(modulus, basis) for basis in bases)


def test_unit_scaling_preserves_coverage_and_transforms_target():
  modulus = 7
  right = (1, 2, 4)
  original_values = {
    bits: sum(bit * weight for bit, weight in zip(bits, right)) % modulus
    for bits in itertools.product((0, 1), repeat=len(right))
  }
  for target in range(1, modulus):
    transformed = scaled_basis(modulus, target, right)
    assert subset_residues(modulus, transformed) == set(range(modulus))
    # Sorting only permutes variables.  Compare the represented-value
    # multisets, which is the invariant used by the generated text catalog.
    assert sorted(subset_residues(modulus, transformed)) == list(range(modulus))
    assert {
      target * value % modulus for value in original_values.values()
    } == set(range(modulus))


def test_product_targets_are_canonicalized_by_unit_orbit():
  assert [canonical_product_target(7, target) for target in range(7)] == [
    0, 1, 1, 1, 1, 1, 1,
  ]
  assert [canonical_product_target(12, target) for target in range(12)] == [
    0, 1, 2, 3, 4, 1, 6, 1, 4, 3, 2, 1,
  ]


def test_square_modular_cover_finds_compact_output_bases():
  outputs = square_output_bases(13, 3, "modular-cover")
  residues = {value * value % 13 for value in range(13)}
  assert len(outputs) == 2
  assert all(residues <= subset_residues(13, basis) for basis in outputs)


def test_direct_prime_zero_product_with_redundant_radices():
  left = (1, 1, 3)
  right = (1, 2, 4)
  words = np.arange(1 << 6, dtype=np.uint64)
  bits = (
    (words[:, None] >> np.arange(6, dtype=np.uint64)) & 1
  ).astype(np.int8)
  features = qubo_features(bits)
  valid_rows, groups = relation_rows(5, left, right, "product", 0, bits)
  assert verify(
    features, valid_rows, groups, direct_prime_zero_coefficients(3, 3)
  )


def test_lifted_feature_order_matches_cryptoqubo_cache_order():
  from sat_qubo.modular_qubo import qubo_energy

  original_variables = 3
  auxiliary_bits = 2
  words = np.arange(1 << (original_variables + auxiliary_bits), dtype=np.uint64)
  bits = (
    (words[:, None] >> np.arange(5, dtype=np.uint64)) & 1
  ).astype(np.int8)
  features = lifted_qubo_features(bits, original_variables)
  coefficients = list(range(1, features.shape[1] + 1))
  expected = [
    qubo_energy(coefficients, row[:original_variables], row[original_variables:])
    for row in bits
  ]
  assert np.array_equal(features @ coefficients, expected)


def test_lifted_relation_groups_include_all_auxiliary_words():
  left = (1, 2)
  right = (1, 2)
  original_variables = len(left) + len(right)
  auxiliary_bits = 2
  words = np.arange(1 << (original_variables + auxiliary_bits), dtype=np.uint64)
  bits = (
    (words[:, None] >> np.arange(6, dtype=np.uint64)) & 1
  ).astype(np.int8)
  valid_rows, groups = lifted_relation_rows(3, 1, left, right, bits)
  assert len(valid_rows) == 8
  assert len(groups) == 2
  # Each semantic pair has one raw representative and that representative
  # occurs with all four auxiliary words.
  assert sorted(map(len, groups)) == [4, 4]


def test_lifted_square_relation_ignores_auxiliary_bits_semantically():
  operand = (1, 2)
  output = (1, 2)
  words = np.arange(1 << 5, dtype=np.uint64)
  bits = (
    (words[:, None] >> np.arange(5, dtype=np.uint64)) & 1
  ).astype(np.int8)
  valid_rows, groups = lifted_relation_rows(
    3, 0, operand, output, bits, "square"
  )
  # There are six valid raw input/output representatives and both values of
  # the auxiliary bit must be available to every semantic group.
  assert len(valid_rows) == 12
  assert len(groups) == 3
  assert all(len(group) % 2 == 0 for group in groups)


def test_asymmetric_pair_iterator_is_cartesian():
  left = [(1, 2), (1, 1)]
  right = [(1, 2, 4), (1, 3, 3), (1, 1, 4)]
  asymmetric = list(pair_iterator(left, right, False))
  symmetric = list(pair_iterator(left, left, True))
  diagonal = list(pair_iterator(left, left, True, True))
  assert len(asymmetric) == 6
  assert len(symmetric) == 3
  assert [(row[0], row[1]) for row in diagonal] == [(0, 0), (1, 1)]


def test_basis_file_width_is_inferred_and_mixed_widths_rejected():
  import pytest

  assert uniform_basis_width([(1, 2), (1, 1)], "left") == 2
  with pytest.raises(ValueError, match="mixes widths"):
    uniform_basis_width([(1, 2), (1, 2, 4)], "right")


def test_merger_prefers_coefficient_then_sparsity(tmp_path, monkeypatch):
  from scripts import merge_modular_basis_pair_catalog as merger

  directory = tmp_path / "parts"
  directory.mkdir()
  base = {
    "modulus": 5,
    "mode": "product",
    "target": 1,
    "left_basis": [1, 1, 2],
    "right_basis": [1, 1, 2],
  }
  records = [
    {**base, "coefficients": [0, 2, 0, 1],
     "max_abs_coefficient": 2, "nonzero_coefficients": 2},
    {**base, "coefficients": [1, 1, 1, 0],
     "max_abs_coefficient": 1, "nonzero_coefficients": 3},
  ]
  (directory / "part.jsonl").write_text(
    "\n".join(json.dumps(record) for record in records) + "\n",
    encoding="utf-8",
  )
  output_jsonl = tmp_path / "catalog.jsonl"
  output_text = tmp_path / "catalog.txt"
  lowq_text = tmp_path / "catalog.maxq2.txt"
  monkeypatch.setattr(
    "sys.argv",
    ["merge", str(directory), "--jsonl", str(output_jsonl), "--text",
     str(output_text), "--lowq-text", str(lowq_text)],
  )
  merger.main()
  chosen = json.loads(output_jsonl.read_text(encoding="utf-8"))
  assert chosen["max_abs_coefficient"] == 1
  assert "p=5 k=1" in output_text.read_text(encoding="utf-8")
  assert "p=5 k=4" not in output_text.read_text(encoding="utf-8")
  assert "native_lowq_certificates=1" in lowq_text.read_text(encoding="utf-8")


def test_merger_drops_unit_equivalent_target_records(tmp_path, monkeypatch):
  from scripts import merge_modular_basis_pair_catalog as merger

  directory = tmp_path / "parts"
  directory.mkdir()
  records = [
    {
      "modulus": 5, "mode": "product", "target": target,
      "left_basis": [1, 2, 2], "right_basis": [1, 2, 2],
      "coefficients": [1, -1], "max_abs_coefficient": 1,
      "nonzero_coefficients": 2,
    }
    for target in (1, 2, 3, 4)
  ]
  (directory / "part.jsonl").write_text(
    "\n".join(json.dumps(record) for record in records) + "\n",
    encoding="utf-8",
  )
  output_jsonl = tmp_path / "catalog.jsonl"
  output_text = tmp_path / "catalog.txt"
  monkeypatch.setattr(
    "sys.argv",
    ["merge", str(directory), "--jsonl", str(output_jsonl),
     "--text", str(output_text)],
  )
  merger.main()
  merged = [
    json.loads(line)
    for line in output_jsonl.read_text(encoding="utf-8").splitlines()
  ]
  assert [record["target"] for record in merged] == [1]
  assert "dropped_unit_equivalent=3" in output_text.read_text(encoding="utf-8")


def test_merger_can_canonicalize_its_only_input_in_place(tmp_path, monkeypatch):
  from scripts import merge_modular_basis_pair_catalog as merger

  catalog = tmp_path / "catalog.jsonl"
  catalog.write_text(json.dumps({
    "modulus": 7, "mode": "product", "target": 1,
    "left_basis": [1, 2, 4], "right_basis": [1, 2, 4],
    "coefficients": [1, -1], "max_abs_coefficient": 1,
    "nonzero_coefficients": 2,
  }) + "\n", encoding="utf-8")
  text = tmp_path / "catalog.txt"
  monkeypatch.setattr("sys.argv", [
    "merge", str(tmp_path), "--jsonl", str(catalog), "--text", str(text),
  ])
  merger.main()
  assert len(catalog.read_text(encoding="utf-8").splitlines()) == 1


def test_merger_prefers_proved_polish_when_quality_ties(tmp_path, monkeypatch):
  from scripts import merge_modular_basis_pair_catalog as merger

  directory = tmp_path / "parts"
  directory.mkdir()
  base = {
    "modulus": 5,
    "mode": "product",
    "target": 1,
    "left_basis": [1, 1, 3],
    "right_basis": [1, 1, 3],
    "coefficients": [1, -1, 0],
    "max_abs_coefficient": 1,
    "nonzero_coefficients": 2,
  }
  records = [
    {**base, "polished": True},
    {**base, "polish": {
      "attempted": True,
      "max_abs_optimal": True,
      "support_optimal": True,
      "l1_optimal": True,
    }},
  ]
  (directory / "part.jsonl").write_text(
    "\n".join(json.dumps(record) for record in records) + "\n",
    encoding="utf-8",
  )
  output_jsonl = tmp_path / "catalog.jsonl"
  output_text = tmp_path / "catalog.txt"
  monkeypatch.setattr(
    "sys.argv",
    ["merge", str(directory), "--jsonl", str(output_jsonl), "--text",
     str(output_text)],
  )
  merger.main()
  chosen = json.loads(output_jsonl.read_text(encoding="utf-8"))
  assert chosen["polish"]["l1_optimal"] is True


def test_only_three_stage_polish_is_terminal():
  from scripts.polish_modular_basis_pair_catalog import fully_polished

  assert not fully_polished({"polished": True})
  assert not fully_polished({"polish": {
    "max_abs_optimal": True,
    "support_optimal": False,
    "l1_optimal": False,
  }})
  assert fully_polished({"polish": {
    "max_abs_optimal": True,
    "support_optimal": True,
    "l1_optimal": True,
  }})


def test_quality_frontier_requires_complete_lower_bound_and_full_polish(
    tmp_path, monkeypatch,
):
  from scripts import summarize_modular_basis_quality_frontier as summary

  for bound, sat in ((1, 0), (2, 1)):
    (tmp_path / f"p7_q{bound}.summary.json").write_text(json.dumps({
      "coefficient_bound": bound,
      "modulus": 7,
      "mode": "product",
      "target": 1,
      "basis_family": "complete-all",
      "right_basis_family": "same",
      "width": 3,
      "right_width": 3,
      "shards": 1,
      "shard_index": 0,
      "pair_count": 3,
      "processed": 3,
      "status_counts": {"sat": sat, "bounded_unsat": 3 - sat},
    }), encoding="utf-8")
  record = {
    "coefficient_bound": 2,
    "pair_index": 0,
    "modulus": 7,
    "mode": "product",
    "target": 1,
    "status": "sat",
    "left_basis": [1, 2, 4],
    "right_basis": [1, 2, 4],
    "coefficients": [0, 2, -1],
    "polish": {
      "max_abs_optimal": True,
      "support_optimal": True,
      "l1_optimal": True,
    },
  }
  (tmp_path / "records.jsonl").write_text(
    json.dumps(record) + "\n", encoding="utf-8"
  )
  output_json = tmp_path / "frontier.json"
  output_text = tmp_path / "frontier.txt"
  monkeypatch.setattr("sys.argv", [
    "summary", str(tmp_path), "--json", str(output_json),
    "--text", str(output_text),
  ])
  summary.main()
  relation = json.loads(output_json.read_text(encoding="utf-8"))["relations"][0]
  assert relation["optimal_maxQ"] == 2
  assert relation["global_lex_optimal"] is True


def test_quality_frontier_proves_threshold_from_incomplete_sat_bound(
    tmp_path, monkeypatch,
):
  from scripts import summarize_modular_basis_quality_frontier as summary

  for bound in (1, 2, 3):
    (tmp_path / f"p23_q{bound}.summary.json").write_text(json.dumps({
      "coefficient_bound": bound,
      "modulus": 23,
      "mode": "product",
      "target": 1,
      "basis_family": "complete-all",
      "right_basis_family": "same",
      "width": 5,
      "right_width": 5,
      "shards": 1,
      "shard_index": 0,
      "pair_count": 1035,
      "processed": 1035,
      "status_counts": {"bounded_unsat": 1035},
    }), encoding="utf-8")
  (tmp_path / "p23_q4.summary.json").write_text(json.dumps({
    "coefficient_bound": 4,
    "modulus": 23,
    "mode": "product",
    "target": 1,
    "basis_family": "complete-all",
    "right_basis_family": "same",
    "width": 5,
    "right_width": 5,
    "shards": 1,
    "shard_index": 0,
    "pair_count": 1035,
    "processed": 1035,
    "status_counts": {"sat": 1, "timeout": 1, "bounded_unsat": 1033},
  }), encoding="utf-8")
  output_json = tmp_path / "frontier.json"
  output_text = tmp_path / "frontier.txt"
  monkeypatch.setattr("sys.argv", [
    "summary", str(tmp_path), "--json", str(output_json),
    "--text", str(output_text),
  ])
  summary.main()
  relation = json.loads(output_json.read_text(encoding="utf-8"))["relations"][0]
  assert relation["proved_unsat_through"] == 3
  assert relation["observed_sat_upper_bound"] == 4
  assert relation["optimal_maxQ"] == 4
  assert relation["global_lex_optimal"] is False


def test_merger_excludes_non_certificates(tmp_path, monkeypatch):
  from scripts import merge_modular_basis_pair_catalog as merger

  directory = tmp_path / "parts"
  directory.mkdir()
  records = [
    {
      "modulus": 7, "mode": "product", "target": 1,
      "left_basis": [1, 2, 4], "right_basis": [1, 2, 4],
      "status": "bounded_unsat",
    },
    {
      "modulus": 7, "mode": "product", "target": 1,
      "left_basis": [1, 2, 4], "right_basis": [1, 3, 3],
      "status": "sat", "coefficients": [0, 1],
      "max_abs_coefficient": 1, "nonzero_coefficients": 1,
    },
  ]
  (directory / "part.jsonl").write_text(
    "\n".join(json.dumps(record) for record in records) + "\n",
    encoding="utf-8",
  )
  output_jsonl = tmp_path / "catalog.jsonl"
  output_text = tmp_path / "catalog.txt"
  monkeypatch.setattr(
    "sys.argv",
    ["merge", str(directory), "--jsonl", str(output_jsonl), "--text",
     str(output_text)],
  )
  merger.main()
  merged = [
    json.loads(line)
    for line in output_jsonl.read_text(encoding="utf-8").splitlines()
  ]
  assert len(merged) == 1
  assert merged[0]["status"] == "sat"
  assert "bounded_unsat" not in output_text.read_text(encoding="utf-8")


def test_generic_coefficient_ladder_keeps_family_scope_explicit(tmp_path):
  from scripts.summarize_modular_coefficient_ladder import summarize

  for bound, statuses in (
      (1, {"relaxation_unsat": 3}),
      (2, {"bounded_unsat": 3}),
      (3, {"sat": 1, "timeout": 2}),
  ):
    (tmp_path / f"p37_q{bound}.summary.json").write_text(json.dumps({
      "coefficient_bound": bound,
      "modulus": 37,
      "mode": "product",
      "target": 1,
      "basis_family": "boundary",
      "right_basis_family": "same",
      "boundary_offsets": [1],
      "width": 6,
      "right_width": 6,
      "shards": 1,
      "shard_index": 0,
      "pair_count": 3,
      "processed": 3,
      "status_counts": statuses,
    }), encoding="utf-8")
  relation = summarize(tmp_path)["relations"][0]
  assert relation["exact_minimum_within_family"] == 3
  assert relation["exact_global_minimum"] is None
  assert relation["global_minimum_width_scope"] is False
