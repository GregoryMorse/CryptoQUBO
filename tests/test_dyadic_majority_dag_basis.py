from scripts.search_dyadic_majority_dag_basis import (
  build_dictionary,
  build_dictionary_with_incumbent,
  majority,
)


def test_majority_truth_table():
  assert [majority(a, b, c) for a in (0, 1) for b in (0, 1)
          for c in (0, 1)] == [0, 0, 0, 1, 0, 1, 1, 1]


def test_nested_dictionary_has_real_parent_options():
  functions = build_dictionary(7)
  direct_count = sum(function.direct for function in functions)
  assert direct_count == 20
  assert len(functions) > direct_count
  assert all(function.parent_options for function in functions[direct_count:])
  assert all(
    0 <= parent < direct_count
    for function in functions[direct_count:]
    for parent in function.parent_options
  )


def test_dictionary_truth_tables_are_unique():
  functions = build_dictionary(8)
  assert len({function.values for function in functions}) == len(functions)


def test_r12_dictionary_contains_verified_thirteen_state_incumbent():
  functions, incumbent = build_dictionary_with_incumbent(12, 7)
  assert len(incumbent["indices"]) == 13
  assert len(incumbent["raw_weights"]) == 11
  assert any("maj(x3,x4,maj(x0,x1,x2))" in function.name
             for function in functions)
