from __future__ import annotations

from scripts.enumerate_vector_output_q2_cells import (
  TOTAL_FUNCTIONS,
  canonical_codes,
  orbit,
  output_word,
  transform_code,
)


def _encode(words: tuple[int, ...]) -> int:
  return sum(word << (2 * index) for index, word in enumerate(words))


def test_output_word_round_trip() -> None:
  words = (0, 1, 2, 3, 3, 2, 1, 0)
  code = _encode(words)
  assert tuple(output_word(code, index) for index in range(8)) == words


def test_coordinate_permutations_form_small_safe_orbits() -> None:
  code = _encode((0, 1, 2, 3, 1, 2, 3, 0))
  members = orbit(code)
  assert code in members
  assert 1 <= len(members) <= 12
  assert min(members) == min(
    transform_code(code, permutation, swap)
    for permutation in __import__("itertools").permutations(range(3))
    for swap in (False, True)
  )


def test_orbit_census_covers_every_vector_function_once() -> None:
  classes = canonical_codes()
  members = [member for _canonical, orbit_members in classes for member in orbit_members]
  assert len(members) == TOTAL_FUNCTIONS
  assert len(set(members)) == TOTAL_FUNCTIONS
