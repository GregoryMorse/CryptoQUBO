from itertools import product

from scripts.search_multiplication_extension_macro import (
  carry_seed,
  carry_projection_seed,
  extension_care_mask,
  make_extension_relation,
)


def test_width_three_extension_relation():
  relation = make_extension_relation(3)
  for factor, selector, low in product(range(8), range(2), range(8)):
    high = low + selector * factor
    bits = tuple(map(int, f"{factor:03b}{selector:b}{low:03b}{high:04b}"))
    assert relation(*bits)


def test_width_three_carry_seeds():
  for carry_index in range(2):
    column, = carry_seed(3, carry_index)
    assert len(column) == 1 << 11
    assert any(column)


def test_reachability_relaxation_only_adds_dont_care_rows():
  exact = make_extension_relation(3)
  care = extension_care_mask(3)
  assert len(care) == 1 << 11
  for row, bits in enumerate(product((0, 1), repeat=11)):
    if exact(*bits) and care[row]:
      assert exact(*bits)
  # A=0 can only expose L=0 from the low multiplier core.
  assert not care[int("00000011111", 2)]


def test_width_four_two_carry_projection():
  seed = carry_projection_seed(4, 2, 1)
  assert len(seed) == 2
  assert all(len(column) == 1 << 14 for column in seed)


def test_width_four_three_bit_source_care_mask():
  care = extension_care_mask(4, source_width=3)
  assert len(care) == 1 << 14
  assert any(care) and not all(care)
