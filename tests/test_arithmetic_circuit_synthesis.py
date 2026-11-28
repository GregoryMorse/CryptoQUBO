from itertools import product

from compiler.arithmetic_circuit_synthesis import (
  synthesize_windowed_multiplication_circuit,
  synthesize_windowed_square_circuit,
)


def _minimum_energy(tile, semantic):
  return min(
    tile.energy(semantic + auxiliary)
    for auxiliary in product(
      (0, 1), repeat=tile.qubo.auxiliary_variables
    )
  )


def test_window_mapper_finds_lexicographic_arithmetic_circuits():
  multiplication3 = synthesize_windowed_multiplication_circuit(3, 3)
  multiplication4 = synthesize_windowed_multiplication_circuit(4, 4)
  square6 = synthesize_windowed_square_circuit(6)

  assert multiplication3.explored_circuits == 8
  assert multiplication3.best.boundaries == (2,)
  assert multiplication3.best.cost == (7, 136, 94)

  assert multiplication4.explored_circuits == 32
  assert multiplication4.best.boundaries == (2,)
  assert multiplication4.best.cost == (14, 2080, 257)

  assert square6.explored_circuits == 256
  assert square6.best.boundaries == (3, 4, 10)
  assert square6.best.cost == (14, 8257, 292)


def test_three_by_three_relation_circuit_projects_exactly():
  tile = synthesize_windowed_multiplication_circuit(3, 3).best.tile
  for left in range(8):
    for right in range(8):
      for output in range(64):
        semantic = (
          tuple((left >> bit) & 1 for bit in range(3))
          + tuple((right >> bit) & 1 for bit in range(3))
          + tuple((output >> bit) & 1 for bit in range(6))
        )
        assert (_minimum_energy(tile, semantic) == 0) == (
          output == left * right
        )
