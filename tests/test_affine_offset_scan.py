from scripts.scan_affine_offset_modular_leaf import radix


def test_radix_parser():
  assert radix("1,2,4,8,8") == (1, 2, 4, 8, 8)
