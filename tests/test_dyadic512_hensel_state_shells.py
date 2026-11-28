from scripts.scan_dyadic512_hensel_state_shells import (
  scan,
  state_features,
)


def test_state_feature_count_and_order():
  row = (1, 0)
  assert tuple(state_features(row, 1)) == (1, 0, 1, 0, 1, 0, 1)


def test_shell_scan_sharding_is_exact():
  # One chart from each half is enough to exercise both affine constants
  # without making the unit test run the full 2,048-LP census.
  first = scan(shard_index=0, shard_count=2048, coefficient_bound=None)
  last = scan(shard_index=2047, shard_count=2048, coefficient_bound=None)
  assert first["total_charts"] == last["total_charts"] == 2048
  assert first["charts_tested"] == last["charts_tested"] == 1
  assert sum(first["status_counts"].values()) == 1
  assert sum(last["status_counts"].values()) == 1
