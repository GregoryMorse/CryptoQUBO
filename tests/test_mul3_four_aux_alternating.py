from pathlib import Path

from scripts.search_mul3_four_aux_alternating import (
  four_column_seed,
  trade_cover_seed,
)


def test_four_column_seed_drops_exactly_one_coordinate():
  certificate = Path(
    "research_results/multiplication_tiles/"
    "mul3_alternating_shards/injective_s0.json"
  )
  columns = four_column_seed(certificate, 2)
  assert len(columns) == 4
  assert all(len(column) == 1 << 12 for column in columns)


def test_trade_cover_seed_expands_four_operand_functions():
  catalog = Path(
    "research_results/multiplication_tiles/mul3_trade_covers_16.json"
  )
  columns = trade_cover_seed(catalog, 0)
  assert len(columns) == 4
  assert all(len(column) == 1 << 12 for column in columns)
