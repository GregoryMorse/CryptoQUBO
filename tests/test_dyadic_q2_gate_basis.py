from scripts.search_dyadic_q2_gate_basis import gate_dictionary


def test_q2_gate_dictionary_is_unique_and_contains_both_nonlinear_classes():
  columns, metadata = gate_dictionary(7)
  assert len(columns) == len(set(columns))
  assert {item["npn_class"] for item in metadata} == {3, 23}
  assert len(columns) > 20
