import numpy as np
import pytest

from scripts.probe_square_residual_selector_repair import released_context,selector_domains


def test_negation_context_changes_covered_partners_not_the_missing_group_list():
    assert released_context(81,[7,8,59,61],[4,5,74,20],6) == (74,73,22,20,4,5)
    assert released_context(81,[7,74],[7,8,74,9],6,'negation') == ()
    assert released_context(81,[7,8],[7,10,11],2,'farkas') == (10,11)


def test_selector_domains_include_covered_incumbent_and_nonzero_alternatives():
    groups = [np.asarray([0,1]),np.asarray([2,3,4,5])]
    energy = np.asarray([2,1,0,1e-10,2,3])
    domains = selector_domains(groups,[1,2],energy,[0],[1],4)
    assert domains[0] == (1,0) and domains[1][0] == 2
    assert set(domains[1]) == {2,3,4,5}
    with pytest.raises(ValueError):
        selector_domains(groups,[1,2],energy,[0],[0],4)
