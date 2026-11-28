from scripts.construct_leaf_gap_tree import subset_residues
from scripts.probe_compact_parent_extensions import candidates


def entry(left, right):
  return (len(left), len(right), left, right, (), (), (), ())


def test_parent_extensions_cover_target_and_record_mixed_ancestry():
  sources = {(3, 1, False): entry((1, 1), (1, 2)),
             (4, 1, False): entry((1, 2), (1, 1, 1))}
  rows = candidates(sources, 5, 8, per_width=20)
  assert rows
  assert any(left != right for left, right, *_ in rows)
  for left, right, left_origins, right_origins in rows:
    assert subset_residues(left, 5) == set(range(5))
    assert subset_residues(right, 5) == set(range(5))
    assert len(left) + len(right) <= 8
    for basis, origins in ((left, left_origins), (right, right_origins)):
      for origin in origins:
        assert basis == tuple(sorted((*origin['parent_basis'], origin['digit'])))
        assert origin['parent_modulus'] < 5


def test_parent_extensions_skip_known_unit_scaling_orbit():
  sources = {(3, 1, False): entry((1, 1), (1, 1)),
             (5, 1, False): entry((1, 1, 2), (1, 1, 2))}
  rows = candidates(sources, 5, 6, per_width=20)
  assert not any(left == right == (1, 1, 2) for left, right, *_ in rows)


def test_native_lp_then_integer_control():
  import pytest
  gp = pytest.importorskip('gurobipy')
  from sat_qubo.modular_qubo import (
    ExistentialModularMultiplicationProblem,
    synthesize_existential_modular_multiplication_qubo,
  )
  problem = ExistentialModularMultiplicationProblem(2, 1, (1,), (1,))
  try:
    result = synthesize_existential_modular_multiplication_qubo(
      problem, 0, coefficient_bound=8, timeout=3, threads=1,
      selector_formulation='big-m', lp_prefilter=True, relaxation_timeout=1)
  except gp.GurobiError as exc:
    if 'User name mismatch' in str(exc) or 'No Gurobi license found' in str(exc):
      pytest.skip(str(exc))
    raise
  assert result.status == 'sat'
  assert result.nsubs == 0
