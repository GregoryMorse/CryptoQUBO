import numpy as np
import pytest

from scripts.probe_partial_square_chart_completion import missing_chart_domains


def test_missing_fiber_domains_preserve_covered_witness_and_include_redundant_states():
    groups = [np.asarray([0,2]),np.asarray([1,3,5])]
    selected,missing,domains = missing_chart_domains(groups,np.asarray([0,2,4,1,9,1]),2)
    assert selected == (0,3) and missing == (1,) and domains == [(3,5)]


def test_partial_completion_rejects_empty_semantic_groups():
    with pytest.raises(ValueError,match='complete semantic'):
        missing_chart_domains([np.asarray([],dtype=int)],np.asarray([0]),2)
