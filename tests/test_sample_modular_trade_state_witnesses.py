from scripts.sample_modular_trade_state_witnesses import sample


def test_p47_sample_colors_all_rows_and_satisfies_trade_layer():
  result = sample(47, 2, 701)
  assert result["residual_trades"] == 10
  assert len(result["state_witnesses"]) == 46
  assert sum(result["state_histogram"].values()) == 46
  assert sum(value > 0 for value in result["state_histogram"].values()) == 4
