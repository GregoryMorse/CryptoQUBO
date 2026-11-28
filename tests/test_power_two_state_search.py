import pytest

from scripts.search_power_two_ambiguous_state_cegar import (
  AmbiguousStateCodebook,
  nonlinear_state,
)
from scripts.search_power_two_plane_free_radix import affine_planes


def _majority(mask: int, bits: tuple[int, int, int]) -> int:
  return int(sum((mask >> bit) & 1 for bit in bits) >= 2)


def test_affine_shell_recovers_r8_majority_state() -> None:
  shell = (170, 204, 56, 240)
  for mask in range(1 << 4):
    expected = (
      3 * _majority(mask, (0, 1, 2))
      + 2 * _majority(mask, (0, 1, 3))
    ) % 4
    assert nonlinear_state(8, mask, 1, shell) == expected


def test_affine_shell_recovers_r9_majority_state() -> None:
  shell = (170, 204, 56, 240, 480)
  gates = (
    ((0, 1, 4), 4),
    ((0, 1, 3), 6),
    ((0, 1, 2), 7),
    ((0, 2, 3), 4),
  )
  for mask in range(1 << 5):
    expected = sum(
      weight * _majority(mask, bits) for bits, weight in gates
    ) % 8
    assert nonlinear_state(9, mask, 1, shell) == expected


def test_r9_majority_qubo_chart_is_not_sidon() -> None:
  gates = (
    (0, 1, 4),
    (0, 1, 3),
    (0, 1, 2),
    (0, 2, 3),
  )
  outputs = tuple(
    sum(_majority(mask, bits) << index
        for index, bits in enumerate(gates))
    for mask in range(1 << 5)
  )
  planes, _incidence = affine_planes(5)
  collisions = sum(
    outputs[first] ^ outputs[second] ^ outputs[third] ^ outputs[fourth]
    == 0
    for first, second, third, fourth in planes
  )
  assert collisions == 216


def test_unsound_affine_cube_compiler_fails_loudly() -> None:
  codebook = AmbiguousStateCodebook(8, (3, 2), 0)
  with pytest.raises(RuntimeError, match="unsound"):
    codebook.compile_affine_cube_nogoods(None)  # type: ignore[arg-type]
