import numpy as np
import pytest
from compiler.branch_carry_recipes import pack_recipes, carry_choices, reject_matching_choices


def branches():
    return [dict(full_parent_row_indices=[0, 1], options=[
        dict(allowed_for_global_join=True, choices=[0, 0]),
        dict(allowed_for_global_join=True, choices=[0, 1]),
        dict(allowed_for_global_join=True, choices=[1, 1])]),
        dict(full_parent_row_indices=[2, 3], options=[
        dict(allowed_for_global_join=True, choices=[0, 0]),
        dict(allowed_for_global_join=True, choices=[1, 1])])]


def test_packed_table_enumerates_literal_recipes_and_exact_conflict_masks():
    table = pack_recipes(branches(), 4); assert table['count'] == 4
    choices = [carry_choices(table, i, 4).tolist() for i in range(4)]
    assert sorted(choices) == sorted([[0, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 1, 1, 1]])
    alive = np.ones(4, dtype=bool); labels = [0, 1, 0, 1]
    # Reject response(row1)=1 AND response(row2)=0.
    removed = reject_matching_choices(table, alive, [(1 + 2) * 4 + 1, 2], labels)
    assert removed == 1 and sum(alive) == 3
    assert [0, 1, 0, 0] not in [carry_choices(table, i, 4).tolist() for i in np.flatnonzero(alive)]


def test_recipe_partition_and_RAM_budget_are_checked_before_allocation():
    with pytest.raises(ValueError, match='RAM'):
        pack_recipes(branches(), 4, maximum_bytes=1)
    bad = branches(); bad[1]['full_parent_row_indices'] = [1, 3]
    with pytest.raises(ValueError, match='partition'):
        pack_recipes(bad, 4)
