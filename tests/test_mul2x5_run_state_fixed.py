from scripts.search_mul2x5_run_state_fixed import (
  VARIANTS,
  run_state_columns,
  run_state_values,
)


_SIMPLE_D4_LABELS = (
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
  0, 8, 4, 12, 2, 10, 6, 14, 0, 8, 4, 12, 2, 10, 6, 14,
  0, 8, 4, 9, 2, 10, 5, 9, 0, 8, 4, 9, 2, 10, 5, 9,
)


def test_simple_extend_restricts_to_the_known_simple_2x4_code():
  for first in range(4):
    for second in range(16):
      values = run_state_values(first, second, "simple-extend")
      label = sum(values[index] << (3 - index) for index in range(4))
      assert label == _SIMPLE_D4_LABELS[16 * first + second]


def test_every_variant_builds_five_boolean_truth_columns():
  for variant in VARIANTS:
    columns = run_state_columns(variant)
    assert len(columns) == 5
    assert all(len(column) == 1 << 14 for column in columns)
    assert all(set(column) <= {0, 1} for column in columns)


def test_sparse_patch_changes_only_the_derived_low_three_bit_event():
  for coordinate in range(5):
    variant = f"patch2-sparse-c{coordinate}"
    for first in range(4):
      for second in range(32):
        base = run_state_values(first, second, "patch2")
        patched = run_state_values(first, second, variant)
        changed = tuple(
          index for index, (left, right) in enumerate(zip(base, patched))
          if left != right
        )
        expected = (coordinate,) if first == 3 and second & 7 == 3 else ()
        assert changed == expected


def test_sparse_delta_family_covers_every_nonzero_five_bit_relabeling():
  base = run_state_values(3, 3, "patch2")
  for delta in range(1, 32):
    patched = run_state_values(3, 3, f"patch2-sparse-d{delta}")
    observed = sum(
      (left ^ right) << (4 - coordinate)
      for coordinate, (left, right) in enumerate(zip(base, patched))
    )
    assert observed == delta
    assert run_state_values(3, 4, f"patch2-sparse-d{delta}") == run_state_values(3, 4, "patch2")
