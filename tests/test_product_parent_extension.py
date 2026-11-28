import pytest

from scripts.probe_product_parent_extension import extend_last_port


@pytest.mark.parametrize('parent,p,basis',[
    (49,53,(1,1,2,4,8,16,17)),
    (49,59,(1,1,2,4,8,16,17)),
    (67,71,(1,1,1,3,3,8,11,17,22)),
    (79,83,(1,1,1,1,1,3,6,11,22,32)),
    (73,97,(1,1,1,1,3,3,9,12,19,23)),
])
def test_same_width_parent_extensions_keep_zero_sum_and_complete_interfaces(parent,p,basis):
    child = extend_last_port(basis,parent,p)
    assert len(child) == len(basis) and sum(child) == p
    assert child[:-1] == basis[:-1]


def test_a_large_gap_or_wrong_parent_is_rejected_before_coefficient_solving():
    with pytest.raises(ValueError,match='misses residues'):
        extend_last_port((1,1,1,3,6,12,23),47,53)
    with pytest.raises(ValueError,match='zero-sum'):
        extend_last_port((1,2),4,5)
