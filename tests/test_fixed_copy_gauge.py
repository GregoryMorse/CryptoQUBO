import pytest
from scripts.optimize_fixed_copy_gauge import optimize_copy_gauge
from scripts.probe_dyadic_joint_orbit_lift import small_control


def test_complete_tiny_copy_gauge_census_and_exact_adapter_agree():
    record=optimize_copy_gauge(small_control(),chunk=1)
    assert record['complete_literal_gauges_tested']==2
    assert record['rank'][:3]==[2,5,6]
    assert record['disjoint_variables']==4
    assert record['best_copy_certificate']['verification']['compositional_integer_proof']


@pytest.mark.parametrize('chunk',[0,1025])
def test_chunk_guard_precedes_any_cube_allocation(chunk):
    with pytest.raises(ValueError,match='finite'):optimize_copy_gauge(small_control(),chunk=chunk)


def test_width_guard_precedes_any_cube_allocation():
    with pytest.raises(ValueError,match='finite'):optimize_copy_gauge(dict(small_control(),variables=26))
