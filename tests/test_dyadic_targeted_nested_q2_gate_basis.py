from scripts.search_dyadic_targeted_nested_q2_gate_basis import build_dictionary


def test_targeted_nested_dictionary_is_unique_and_closure_annotated():
  columns, metadata, direct_count = build_dictionary(8)
  assert len(columns) == len(set(columns))
  assert len(columns) > direct_count
  assert all(item["direct"] for item in metadata[:direct_count])
  assert all(
    not item["direct"] and item["parent_options"]
    for item in metadata[direct_count:]
  )
