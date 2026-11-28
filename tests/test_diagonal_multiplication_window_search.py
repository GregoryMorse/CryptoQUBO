from scripts.search_diagonal_multiplication_window import (
  composed_transition_seed,
  diagonal_window_seed,
  interior_diagonal_window,
  projected_composed_transition_seed,
  product_balance_seed,
  projected_product_balance_seed,
)
from scripts.search_diagonal_multiplication_transition import (
  diagonal_transition_seed,
)
from compiler.diagonal_multiplication_qubo import (
  DiagonalMultiplicationTransition,
)
from compiler.multiplication_window_qubo import (
  multiplication_window_product_balance_tile,
  multiplication_window_product_witnesses,
)


def test_m4_two_column_window_contains_two_full_diagonals():
  relation = interior_diagonal_window(4, 2)
  assert relation.first_bits == 4
  assert relation.second_bits == 5
  assert (relation.start, relation.stop) == (3, 5)
  assert relation.carry_in_bits == relation.carry_out_bits == 2
  assert relation.input_count == 15
  counts = [
    sum(first + second == column for first, second in relation.products)
    for column in range(relation.start, relation.stop)
  ]
  assert counts == [4, 4]


def test_window_structural_seeds_have_requested_width():
  relation = interior_diagonal_window(4, 2)
  for kind in ("products", "carry-products", "threshold-products", "mixed"):
    columns, names = diagonal_window_seed(relation, 4, kind, seed=19)
    assert len(columns) == len(names) == 4
    assert len(set(columns)) == 4
    assert all(len(column) == 1 << relation.input_count for column in columns)


def test_composed_m4_two_column_source_has_eight_exact_state_bits():
  relation = interior_diagonal_window(4, 2)
  transition_columns = diagonal_transition_seed(
    DiagonalMultiplicationTransition(4), 3, "products", seed=2120
  )
  columns = composed_transition_seed(relation, transition_columns)
  assert len(columns) == 3 + 2 + 3
  assert all(len(column) == 1 << relation.input_count for column in columns)
  assert len({
    sum(column[row] << (7 - index) for index, column in enumerate(columns))
    for row, valid in enumerate(relation.table) if valid
  }) == 111


def test_composed_source_supports_every_one_coordinate_descent_seed():
  relation = interior_diagonal_window(4, 2)
  transition_columns = diagonal_transition_seed(
    DiagonalMultiplicationTransition(4), 3, "products", seed=2120
  )
  for omitted in range(8):
    columns = projected_composed_transition_seed(
      relation, transition_columns, omitted
    )
    assert len(columns) == 7


def test_two_column_global_balance_is_an_exact_seven_witness_source():
  relation = interior_diagonal_window(4, 2)
  for absorbed in range(4):
    tile = multiplication_window_product_balance_tile(relation, absorbed)
    witnesses = multiplication_window_product_witnesses(relation, absorbed)
    columns, names = product_balance_seed(relation, absorbed)
    assert tile.local_auxiliaries == len(witnesses) == len(columns) == 7
    assert names == tuple(f"a{i}*b{j}" for i, j in witnesses)
    for row, (valid, raw) in enumerate(zip(relation.table, relation.row_values)):
      assignment = dict(zip(
        relation.variable_names,
        tuple((row >> (relation.input_count - 1 - bit)) & 1
              for bit in range(relation.input_count)),
      ))
      assignment.update({
        f"__window_product_{index}": column[row]
        for index, column in enumerate(columns)
      })
      assert tile.is_valid(assignment) == valid
      if valid:
        assert tile.energy(assignment) == 0


def test_global_balance_supplies_all_six_coordinate_descent_seeds():
  relation = interior_diagonal_window(4, 2)
  for absorbed in range(4):
    for omitted in range(7):
      columns, names = projected_product_balance_seed(
        relation, absorbed, omitted
      )
      assert len(columns) == len(names) == 6
