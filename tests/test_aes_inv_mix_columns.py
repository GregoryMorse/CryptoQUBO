import random

import logic_crypto  # noqa: F401 - wires the legacy QUBO modules together
from sat_qubo.aes_qubo import (
  AES_decrypt_no_tab,
  AES_set_encrypt_key_qubo,
  AES_INV_MIX_COLUMN_REVERSED_BASIS,
  AES_INV_MIX_COLUMN_SOURCE_MASKS,
  AES_MIX_COLUMN_SOURCE_MASKS,
  aes_encrypt,
  inv_mix_columns_expanded,
  inv_mix_columns_reversed,
  mix_columns,
)
from sat_qubo.cnf_tools import (
  AFFINEOUTPUTBASIS,
  MULTIXNOR,
  MULTIXOR,
  integer_to_bits,
  var_to_bits,
  wff_outputs_to_cnf_unconstrained,
)
from sat_qubo.ksat_qubo import expand_affine_output_bases


def _state_from_column_values(values):
  return [
    [
      integer_to_bits((value >> (8 * byte_index)) & 0xFF, 8)
      for byte_index in range(4)
    ]
    for value in values
  ]


def _column_values(state):
  return [
    sum(
      int(bit) << (8 * byte_index + bit_index)
      for byte_index, byte in enumerate(column)
      for bit_index, bit in enumerate(byte)
    )
    for column in state
  ]


def _gf2_compose_rows(left, right):
  return tuple(
    sum(
      (1 << input_index)
      for input_index in range(32)
      if sum(
        bool(left[output_index] & (1 << middle_index))
        and bool(right[middle_index] & (1 << input_index))
        for middle_index in range(32)
      ) & 1
    )
    for output_index in range(32)
  )


def test_forward_and_inverse_column_masks_are_exact_inverses():
  identity = tuple(1 << index for index in range(32))
  assert _gf2_compose_rows(
    AES_MIX_COLUMN_SOURCE_MASKS,
    AES_INV_MIX_COLUMN_SOURCE_MASKS,
  ) == identity
  assert _gf2_compose_rows(
    AES_INV_MIX_COLUMN_SOURCE_MASKS,
    AES_MIX_COLUMN_SOURCE_MASKS,
  ) == identity


def test_reversed_inv_mix_matches_conventional_expansion():
  rng = random.Random(0xA35)
  cases = [0, (1 << 32) - 1]
  cases.extend(1 << index for index in range(32))
  cases.extend(rng.getrandbits(32) for _ in range(100))
  for start in range(0, len(cases), 4):
    values = (cases[start:start + 4] + [0] * 4)[:4]
    reversed_state = _state_from_column_values(values)
    expanded_state = _state_from_column_values(values)
    inv_mix_columns_reversed(reversed_state)
    inv_mix_columns_expanded(expanded_state)
    assert _column_values(reversed_state) == _column_values(expanded_state)


def test_reversed_inv_mix_is_the_inverse_of_mix_columns():
  rng = random.Random(0x1A2B3C)
  for _ in range(100):
    values = [rng.getrandbits(32) for _ in range(4)]
    state = _state_from_column_values(values)
    inv_mix_columns_reversed(state)
    mix_columns(state)
    assert _column_values(state) == values


def test_reversed_inv_mix_decrypts_all_aes_key_sizes():
  plaintext = b"reverse-mix-test"
  key_material = b"abcdefghijklmnopqrstuvwxyzABCDEF"
  for key_size in (128, 192, 256):
    key = key_material[:key_size // 8]
    ciphertext = aes_encrypt(plaintext, key)
    key_bits = [
      bit
      for value in key
      for bit in integer_to_bits(value, 8)
    ]
    ciphertext_bits = [
      bit
      for value in ciphertext
      for bit in integer_to_bits(value, 8)
    ]
    actual_bits = AES_decrypt_no_tab(
      ciphertext_bits,
      AES_set_encrypt_key_qubo(key_bits, key_size),
    )
    actual = bytes(
      sum(int(bit) << bit_index for bit_index, bit in enumerate(byte))
      for byte in (
        actual_bits[offset:offset + 8]
        for offset in range(0, 128, 8)
      )
    )
    assert actual == plaintext


def test_symbolic_reversed_rows_have_forward_mix_sparsity():
  state = [
    [var_to_bits(f"x_{column}_{byte}_", 8) for byte in range(4)]
    for column in range(4)
  ]
  inv_mix_columns_reversed(state)
  outputs = [bit for column in state for byte in column for bit in byte]
  _cnf, _varmap, submap, _formmaps, _results = (
    wff_outputs_to_cnf_unconstrained(outputs)
  )
  tagged = [
    relation
    for relation in submap
    if len(relation[1]) == 2
    and relation[1][0] == AFFINEOUTPUTBASIS
  ]
  assert len(tagged) == 4
  assert all(
    relation[1][1][0][2] == AES_INV_MIX_COLUMN_REVERSED_BASIS
    for relation in tagged
  )
  rows = expand_affine_output_bases(tagged)
  assert len(rows) == 128
  assert all(relation[1][0] in (MULTIXOR, MULTIXNOR) for relation in rows)
  row_weights = [len(outputs) + len(relation[1][1]) for outputs, relation in rows]
  assert sum(row_weights) == 864
  assert max(row_weights) == 8
