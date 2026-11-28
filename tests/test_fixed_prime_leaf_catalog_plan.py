from pathlib import Path

from scripts.plan_fixed_prime_leaf_catalog import plan_catalog, render_summary


ROOT = Path(__file__).resolve().parents[1]


def test_fixed_prime_leaf_catalog_targets_2048_and_4096_bits_exactly():
  payload = plan_catalog(
    (2048, 4096), ROOT / "sat_qubo" / "data" / "qubo_mod_n_eq_k.json"
  )
  assert payload["current_contiguous_prime_frontier"] == 79
  assert payload["current_contiguous_prime_count"] == 22
  assert 100 < payload["current_contiguous_coverage_bits"] < 102

  records = {record["product_bits"]: record for record in payload["targets"]}
  assert records[2048]["required_prime_count"] == 234
  assert records[2048]["maximum_required_prime"] == 1481
  assert records[2048]["cached_required_count"] == 22
  assert records[2048]["missing_required_count"] == 212
  assert records[4096]["required_prime_count"] == 419
  assert records[4096]["maximum_required_prime"] == 2897
  assert records[4096]["cached_required_count"] == 22
  assert records[4096]["missing_required_count"] == 397
  for record in records.values():
    assert record["covered_bits"] >= record["product_bits"]
    assert record["first_missing_prime"] == 83

  summary = render_summary(payload)
  assert "bits=2048 factor_bits=1024 primes=234 max_p=1481" in summary
  assert "bits=4096 factor_bits=2048 primes=419 max_p=2897" in summary
