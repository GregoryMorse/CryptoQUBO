"""The server resource invariants must fail closed before any child launches."""

import sys
import types

import pytest


@pytest.fixture
def budget_validator(monkeypatch):
  if sys.platform == 'win32':
    monkeypatch.setitem(sys.modules, 'resource', types.SimpleNamespace())
  from scripts.run_bounded_research_campaign import validate_budget
  return validate_budget


def test_resource_budget_accepts_conservative_limits(budget_validator):
  budget_validator(256 << 30, 32 << 30, 0, 6 << 30, 4, 16, 128)


@pytest.mark.parametrize('hard,swap,child,parallel,cpus', [
  (None, 0, 6, 4, 16), (129, 0, 6, 4, 16),
  (32, 1, 6, 4, 16), (32, 0, 8, 4, 16),
  (32, 0, 6, 4, 65),
])
def test_resource_budget_rejects_unsafe_limits(budget_validator, hard, swap, child, parallel, cpus):
  with pytest.raises(ValueError):
    budget_validator(256 << 30, None if hard is None else hard << 30,
                     swap, child << 30, parallel, cpus, 128)


def test_simultaneous_campaigns_cannot_exceed_half_ram(budget_validator):
  from scripts.run_bounded_research_campaign import validate_aggregate_memory
  validate_aggregate_memory(256 << 30, [32 << 30, 32 << 30, 16 << 30])
  with pytest.raises(ValueError, match='combined'):
    validate_aggregate_memory(256 << 30, [64 << 30, 65 << 30])
  with pytest.raises(ValueError, match='finite'):
    validate_aggregate_memory(256 << 30, ['max'])
