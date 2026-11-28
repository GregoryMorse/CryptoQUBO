import inspect

from compiler.alternating_relation_exposure_qubo import (
  search_alternating_relation_qubo,
)


def test_stable_separation_is_an_opt_in_search_policy():
  parameter = inspect.signature(
    search_alternating_relation_qubo
  ).parameters["stable_separation"]
  assert parameter.default is False


def test_fixed_auxiliary_prefix_is_an_opt_in_search_policy():
  parameter = inspect.signature(
    search_alternating_relation_qubo
  ).parameters["fixed_auxiliary_prefix"]
  assert parameter.default == 0
