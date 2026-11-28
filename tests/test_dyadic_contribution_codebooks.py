import itertools

from compiler.atom_qubo import evaluate_qubo, qubo_coefficient_count
from scripts.scan_dyadic_contribution_grouped_codes import _codebooks
from scripts.search_dyadic_contribution_codebook import _target
from scripts.search_dyadic_contribution_stripped import _lift


def test_complete_five_weight_codebook_count():
  assert sum(1 for _weights, _decoded in _codebooks()) == 4220


def test_unique_two_state_boolean_merge_is_equal_weight_xor():
  _table, codes, _seeds, _offset, _inputs, states = _target()
  rows = [
    (tuple((state.column >> word) & 1 for state in states), codes[word])
    for word in range(64)
  ]
  solutions = []
  for first, second in itertools.combinations(range(6), 2):
    remaining = [index for index in range(6)
                 if index not in (first, second)]
    for truth_mask in range(16):
      labels = {}
      for state, contribution in rows:
        merged = (truth_mask >> (2 * state[first] + state[second])) & 1
        label = tuple(state[index] for index in remaining) + (merged,)
        if label in labels and labels[label] != contribution:
          break
        labels[label] = contribution
      else:
        for weights in itertools.product(range(16), repeat=5):
          if all(sum(weight * bit for weight, bit in zip(weights, label)) % 16
                 == contribution
                 for label, contribution in labels.items()):
            solutions.append((first, second, truth_mask, weights))
  assert solutions == [(4, 5, 0b0110, (15, 6, 12, 4, 8))]


def test_every_affine_offset_is_a_coordinate_complement_gauge():
  for weights, decoded in _codebooks():
    representatives = {residue: decoded.index(residue) for residue in range(16)}
    for offset, state in representatives.items():
      flipped_weights = tuple(
        (-weight) % 16 if bit else weight
        for weight, bit in zip(weights, _bits(state, 5))
      )
      added_offset = sum(
        weight * bit for weight, bit in zip(weights, _bits(state, 5))
      ) % 16
      assert added_offset == offset
      for word in range(32):
        original_bits = _bits(word, 5)
        transformed_bits = tuple(
          bit ^ flip for bit, flip in zip(original_bits, _bits(state, 5))
        )
        assert (
          sum(weight * bit for weight, bit
              in zip(flipped_weights, transformed_bits)) + offset
        ) % 16 == sum(weight * bit for weight, bit
                      in zip(weights, original_bits)) % 16


def _bits(value, width):
  return tuple((value >> shift) & 1 for shift in range(width - 1, -1, -1))


def test_lift_inserts_three_free_input_ports_without_changing_energy():
  reduced = tuple((index % 7) - 3
                  for index in range(qubo_coefficient_count(11)))
  full = _lift(reduced)
  for reduced_word in range(1 << 11):
    reduced_bits = _bits(reduced_word, 11)
    expected = evaluate_qubo(reduced, reduced_bits)
    for free in range(8):
      full_bits = (*_bits(free, 3), *reduced_bits)
      assert evaluate_qubo(full, full_bits) == expected
