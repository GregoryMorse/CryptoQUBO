import pytest

from scripts.search_ternary_merged_bitvector_cell import BitvectorZeroMaster,maximum_master_addition
from scripts.search_ternary_merged_inverse_cell import EXACT_SEED


def test_seven_bit_master_arithmetic_cannot_wrap():
    for weights in ((i,j) for i in range(1,5) for j in range(i,5)):
        assert 0<=maximum_master_addition(weights)<=104<128


def test_exact_bitvector_master_reproduces_known_field_seed():
    pytest.importorskip('z3')
    master=BitvectorZeroMaster((3,3),seed_only=True)
    status,labels,selected=master.check(3)
    assert status=='sat' and labels==tuple(map(int,EXACT_SEED))
    assert len(selected)>=54
