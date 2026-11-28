from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache, save_modular_cache
from scripts.audit_modular_qubo_cache import cache_gap_report


def test_catalog_quality_audit_flags_large_target_one_coefficients(tmp_path):
  # Do not freeze an old offender list: successful coefficient polishing must
  # be allowed to remove a prime from it. Add 4097*(1-x0), nonnegative and
  # zero on this tiny unit-product relation, as a stable gcd=1 control.
  source = load_modular_cache(DEFAULT_MODULAR_CACHE)
  large = list(source[(2, 1, False)])
  large[6] = list(large[6])
  large[6][0] -= 4097
  large[6][-1] += 4097
  cache = tmp_path / 'quality_control.json'
  save_modular_cache(cache, {(2, 1, False): tuple(large),
                           (3, 1, False): source[(3, 1, False)]})
  report = cache_gap_report(cache, 3, max_coefficient=4096)
  offenders = {
    (record["modulus"], record["target"], record["square"])
    for record in report["coefficient_quality_offenders"]
  }
  assert offenders == {(2, 1, False)}
