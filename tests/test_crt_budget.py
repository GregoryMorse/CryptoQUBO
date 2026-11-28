import math

import pytest

from sat_qubo.crt_budget import (
  allocate_crt_auxiliary_budget,
  crt_modulus_auxiliary_allowance,
)


def test_crt_local_allowance_is_information_weighted():
  allowance = crt_modulus_auxiliary_allowance(4093, 4096)
  assert allowance == pytest.approx(
    math.log2(4093) * math.log2(4096)
  )
  assert 143 < allowance < 144


def test_crt_ceil_rounding_only_adds_one_per_modulus():
  plan = allocate_crt_auxiliary_budget((101, 103, 107), 1024)
  assert plan.covered_bits == pytest.approx(
    sum(math.log2(value) for value in (101, 103, 107))
  )
  assert plan.global_budget >= math.ceil(plan.exact_global_allowance)
  assert plan.rounding_excess < len(plan.allocations)


def test_crt_balanced_rounding_preserves_integral_global_allowance():
  plan = allocate_crt_auxiliary_budget(
    (101, 103, 107), 1024, scale=0.5, rounding="balanced"
  )
  assert plan.global_budget == math.ceil(plan.exact_global_allowance)
  assert plan.rounding_excess == 0


def test_crt_allocation_rejects_overlapping_moduli():
  with pytest.raises(ValueError, match="coprime"):
    allocate_crt_auxiliary_budget((8, 12), 128)
