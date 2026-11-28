from scripts.probe_compact_crt_assembly import probe_case, render_text


def test_compact_leaf_probe_separates_leaf_and_adapter_coefficients():
  case = probe_case(4, 13 * 13, (2, 3, 5, 11))
  assert case["crt_product"] > case["coverage_limit"]
  assert case["maximum_raw_leaf_coefficient"] <= 2
  assert all(leaf["fits_operand_width"] for leaf in case["raw_leaves"])
  assert case["maximum_single_block_coefficient"] > 2
  assert case["assembled"]["max_abs_coefficient"] >= (
    case["maximum_single_block_coefficient"]
  )
  assert case["assembled"]["coefficient_gcd"] == 1
  assert case["assembled"]["quadratic_terms"] > 0
  localized = case["localized_input_assembly"]
  assert localized["max_abs_coefficient"] <= (
    case["maximum_single_block_coefficient"] + 2
  )
  assert localized["replica_variables"] == 2 * 4 * (4 - 1)
  assert localized["variables"] > case["assembled"]["variables"]
  balanced = case["localized_input_assemblies"]["balanced"]
  assert balanced["replica_variables"] == localized["replica_variables"]
  assert balanced["equality_terms"] == localized["equality_terms"]
  assert balanced["variables"] == localized["variables"]
  assert balanced["equality_depth"] < localized["equality_depth"]
  accounting = case["input_distribution_accounting"]
  assert accounting["independent_input_signals"] == 2 * 4
  assert accounting["block_input_occurrences"] == 2 * 4 * 4
  assert accounting["minimum_replicas_in_scalar_copy_architecture"] == (
    2 * 4 * (4 - 1)
  )
  assert accounting["independent_distribution_trees"] == 2 * 4
  assert not accounting["single_scalar_tree_is_sufficient"]
  grouped = case["grouped_scalar_assemblies"]
  assert grouped["1"]["replica_variables"] == 2 * 4 * (4 - 1)
  assert grouped["4"]["replica_variables"] == 0
  assert grouped["4"]["variables"] == case["assembled"]["variables"]
  assert grouped["1"]["max_abs_coefficient"] <= grouped["4"][
    "max_abs_coefficient"
  ]
  for row in accounting["grouped_scalar_tradeoff"]:
    assert row["instance_capacity"] >= (
      accounting["block_input_occurrences"]
    )
  best = case["best_scalar_group_partitions"]
  assert best["1"]["replica_variables"] == 0
  assert best["4"]["replica_variables"] == 2 * 4 * (4 - 1)
  assert best["2"]["partitions_scanned"] == 7
  assert best["2"]["max_abs_coefficient"] <= grouped["2"][
    "max_abs_coefficient"
  ]


def test_compact_leaf_probe_text_names_all_three_layers():
  case = probe_case(4, 13 * 13, (2, 3, 5, 11))
  text = render_text({"cases": [case]})
  assert "raw_maxQ=2" in text
  assert "block_maxQ=" in text
  assert "assembled_maxQ=" in text
  assert "localized_maxQ=" in text
  assert "balanced_vars=" in text
  assert "balanced_depth=" in text
  assert "group_tradeoff=" in text
  assert "best_partitions=" in text
