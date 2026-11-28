from __future__ import annotations

from scripts.enumerate_parity_companion_q2_cells import (
  canonical_pairs,
  pair_orbit,
  scalar_value,
  transform_scalar,
)


def test_scalar_permutation_preserves_truth_table_size() -> None:
  code = 0b11101000
  transformed = transform_scalar(code, (2, 0, 1))
  assert 0 <= transformed < 256
  assert sum(scalar_value(code, word) for word in range(8)) == sum(
    scalar_value(transformed, word) for word in range(8)
  )


def test_pair_orbit_includes_swapped_canonical_pair() -> None:
  members = pair_orbit(0b10010110, 0b11101000)
  assert tuple(sorted((0b10010110, 0b11101000))) in members
  assert 1 <= len(members) <= 6


def test_pair_quotient_covers_every_unordered_pair() -> None:
  classes = canonical_pairs()
  members = [member for _canonical, orbit_members in classes for member in orbit_members]
  assert len(members) == 256 * 257 // 2
  assert len(set(members)) == len(members)
