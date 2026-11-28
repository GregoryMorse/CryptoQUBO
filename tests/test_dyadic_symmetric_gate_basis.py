from scripts.search_dyadic_symmetric_gate_basis import (
  symmetric_gate_dictionary,
)


def test_dictionary_contains_three_input_parity() -> None:
  columns, metadata = symmetric_gate_dictionary(5, 3, 3)
  target = bytes(
    ((word & 1) + ((word >> 1) & 1) + ((word >> 2) & 1)) & 1
    for word in range(16)
  )
  assert target in columns
  item = metadata[columns.index(target)]
  assert item["inputs"] == [0, 1, 2]
  assert item["accepted_weights"] == [1, 3]


def test_dictionary_contains_complemented_literal_majority() -> None:
  columns, metadata = symmetric_gate_dictionary(5, 3, 3)
  target = bytes(
    int(((1 - (word & 1)) + ((word >> 1) & 1)
         + ((word >> 2) & 1)) >= 2)
    for word in range(16)
  )
  assert target in columns
  item = metadata[columns.index(target)]
  assert item["inputs"] == [0, 1, 2]
  assert item["complemented_inputs"] == [0]


def test_dictionary_is_deduplicated_and_nontrivial() -> None:
  columns, _metadata = symmetric_gate_dictionary(5, 2, 3)
  assert len(columns) == len(set(columns))
  assert bytes(16) not in columns
  assert bytes([1]) * 16 not in columns
  raw = {
    bytes((word >> bit) & 1 for word in range(16))
    for bit in range(4)
  }
  assert not raw.intersection(columns)
