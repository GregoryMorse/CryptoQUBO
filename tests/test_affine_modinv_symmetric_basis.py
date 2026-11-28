from scripts.search_affine_modinv_symmetric_basis import (
  _split_duplicate_weight,
  technology_dictionary,
)


def test_q2_dictionary_is_exact_small_gadget_family() -> None:
  _columns, metadata, costs = technology_dictionary(5, "q2_basic", 3)
  assert metadata
  assert set(costs) == {2}
  assert all(
    (
      item["arity"] == 2
      and tuple(item["accepted_weights"])
      in ((0,), (2,), (0, 1), (1, 2))
    )
    or (
      item["arity"] == 3
      and tuple(item["accepted_weights"]) in ((0, 1), (2, 3))
    )
    for item in metadata
  )


def test_q2_dictionary_exposes_full_bounded_symmetric_catalog() -> None:
  _columns, metadata, costs = technology_dictionary(5, "q2", 3)
  assert metadata
  assert min(costs) == 1
  assert any(
    item["arity"] == 3
    and tuple(item["accepted_weights"]) == (0, 2)
    for item in metadata
  )
  assert all(item["technology_cap"] == 2 for item in metadata)
  assert all(
    item["technology_cost"] == 1 + item["technology_auxiliaries"]
    for item in metadata
  )


def test_duplicate_weight_split_is_nonzero_and_exact() -> None:
  for modulus in (5, 23, 29):
    for weight in range(1, modulus):
      first, second = _split_duplicate_weight(weight, modulus)
      assert first and second
      assert (first + second) % modulus == weight
