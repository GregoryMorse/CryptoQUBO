import itertools

from sat_qubo.modular_qubo import qubo_energy
from scripts.search_p23_q2_template_partitions import (
  flatten_one_auxiliary_coefficients,
  partitions,
)


def test_one_auxiliary_flattening_preserves_every_energy():
  original_width = 3
  # CryptoQUBO order: original linear, original pairs, original-aux,
  # auxiliary linear, constant.
  coefficients = tuple(range(11))
  flattened = flatten_one_auxiliary_coefficients(coefficients, original_width)
  for original in itertools.product((0, 1), repeat=original_width):
    for auxiliary in ((0,), (1,)):
      flat_bits = (*original, *auxiliary)
      from_flat = 0
      cursor = 0
      for bit in flat_bits:
        from_flat += flattened[cursor] * bit
        cursor += 1
      for first in range(len(flat_bits)):
        for second in range(first + 1, len(flat_bits)):
          from_flat += flattened[cursor] * flat_bits[first] * flat_bits[second]
          cursor += 1
      from_flat += flattened[cursor]
      assert from_flat == qubo_energy(coefficients, original, auxiliary)


def test_width13_partition_count_up_to_side_swap():
  assert len(tuple(partitions(13))) == 3003
