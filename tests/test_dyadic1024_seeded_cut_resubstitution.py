from scripts.search_dyadic1024_seeded_cut_resubstitution import (
  MODULUS,
  ROWS,
  candidate_pool,
  seed_columns,
)


def test_known_seed_columns_are_boolean_and_distinct():
  columns = seed_columns()
  assert len(columns) == 6
  assert len(set(columns)) == 6
  assert all(len(column) == ROWS for column in columns)
  assert all(set(column) <= {0, 1} for column in columns)
  assert MODULUS == 1024


def test_cut_pool_is_structurally_hashed_and_nontrivial():
  retained = (0, 1, 2, 3)
  pool = candidate_pool(retained)
  columns = [column for column, _metadata in pool]
  assert len(columns) == len(set(columns))
  assert len(columns) > 100
  assert all(
    metadata["direct_maxQ"] == 3 for _column, metadata in pool
  )
