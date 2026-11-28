from scripts.probe_p23_digit_coordinate_qubos import (
  MODULUS,
  balanced_digits,
  decoder,
  gray_decode,
  naf_digits,
  relation,
)


def test_gray_decoder_is_a_permutation():
  assert sorted(gray_decode(word, 5) for word in range(32)) == list(range(32))


def test_balanced_and_naf_roundtrips():
  for value in range(23):
    digits = balanced_digits(value, 4, 3)
    assert sum(digit * 4**index for index, digit in enumerate(digits)) == value
  for value in range(-11, 12):
    digits = naf_digits(value, 5)
    assert sum(digit << index for index, digit in enumerate(digits)) == value
    assert all(not (digits[i] and digits[i + 1]) for i in range(4))


def test_every_decoder_covers_all_inverse_semantics():
  names = (
    "binary-total", "binary-range", "gray-total", "gray-range",
    "booth4-total", "booth4-canonical", "booth8-total",
    "booth8-canonical", "naf-total", "naf-canonical",
    "carry-save-total", "zeckendorf-total", "zeckendorf-canonical",
  )
  for name in names:
    values, metadata = decoder(name)
    assert len(values) == 1 << metadata["width"]
    assert set(range(MODULUS)) <= set(map(int, values))
    _valid, groups = relation(values)
    assert len(groups) == MODULUS - 1


def test_total_signed_digit_decoders_are_exactly_additive_radices():
  for name in (
      "binary-total", "booth4-total", "booth8-total", "naf-total",
      "carry-save-total", "zeckendorf-total",
  ):
    values, metadata = decoder(name)
    basis = metadata["equivalent_additive_basis"]
    for word, value in enumerate(values):
      decoded = sum(
        weight * ((word >> bit) & 1)
        for bit, weight in enumerate(basis)
      ) % MODULUS
      assert decoded == value


def test_canonical_zeckendorf_words_have_no_adjacent_ones():
  values, _metadata = decoder("zeckendorf-canonical")
  for word, value in enumerate(values):
    if value < 0:
      continue
    assert word & (word >> 1) == 0
