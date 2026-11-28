from scripts.search_fixed_radix_forest_benders import selected_rows


class Variable:
  def __init__(self, value):
    self.X = value


def test_selected_rows_chooses_largest_master_value_per_group():
  groups = ((4, 9), (2, 7, 11))
  variables = {
    2: Variable(0), 4: Variable(0), 7: Variable(1),
    9: Variable(1), 11: Variable(0),
  }
  assert selected_rows(groups, variables) == (9, 7)
