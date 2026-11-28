from scripts.exactify_zero_auxiliary_codebook import parse_bounds


def test_parse_bounds_sorts_and_deduplicates():
  assert parse_bounds("128,32,64,32") == (32, 64, 128)
