import pytest
from scripts.search_threshold_native_frontier import validate_limits


def test_reviewed_native_search_limits_match_inner_engines():
    validate_limits(120,8,20000,2000,8192)
    validate_limits(1,1,1,1,0)


@pytest.mark.parametrize('limits',[(180,1,5000,900,4096),(120,1,5000,900,20000),
    (0,1,1,1,0),(1,9,1,1,0),(1,1,20001,1,0),(1,1,1,2001,0),(1,1,1,1,-1)])
def test_out_of_range_requests_fail_before_loading_sources_or_starting_solves(limits):
    with pytest.raises(ValueError):validate_limits(*limits)
