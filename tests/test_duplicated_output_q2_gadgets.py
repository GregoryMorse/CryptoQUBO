from scripts.enumerate_duplicated_output_q2_gadgets import (
  essential_input_indices,
  function_value,
  npn_canonical,
  npn_canonical_map,
  transform_code,
)


def test_function_code_uses_little_endian_input_index():
  # AND has only the 11 row set.
  assert [function_value(8, (a, b)) for a in (0, 1) for b in (0, 1)] == [
    0, 0, 0, 1,
  ]
  assert essential_input_indices(8, 2) == (0, 1)
  assert essential_input_indices(10, 2) == (0,)


def test_npn_canonical_is_invariant():
  code = 0b11101000  # three-input majority
  transformed = transform_code(code, 3, (2, 0, 1), 0b101, 1)
  assert npn_canonical(code, 3) == npn_canonical(transformed, 3)


def test_orbit_map_matches_direct_canonicalization():
  mapping = npn_canonical_map(3)
  assert len(mapping) == 256
  assert all(mapping[code] == npn_canonical(code, 3) for code in range(256))
