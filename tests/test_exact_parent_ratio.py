from itertools import product
import pytest
from scripts.compile_conditional_promoted_carry import exact_parent_ratio
from sat_qubo.modular_qubo import qubo_energy


def test_exact_parent_ratio_improves_weak_global_cell_minimum_and_has_extremal_witness():
    # P=4x, C=-9x+2y. Global-minimum repair gives10, but lambda3 suffices.
    parent=(4,0,0,0);cell=(-9,2,0,0)
    proof=exact_parent_ratio(parent,cell,2)
    assert proof['smallest_positive_integer_parent_multiplier']==3
    assert proof['assignments_checked']==4 and proof['parent_zero_rows_checked']==2
    for bits in product((0,1),repeat=2):
        p=qubo_energy(parent,bits);c=qubo_energy(cell,bits)
        if p:assert 3*p+c>=1
    assert qubo_energy(parent,tuple(proof['extremal_word']>>i&1 for i in range(2)))>0


def test_parent_ratio_rejects_negative_parent_and_negative_cell_on_parent_zero_domain():
    with pytest.raises(ValueError,match='negative parent'):exact_parent_ratio((-1,0), (0,0),1)
    with pytest.raises(ValueError,match='parent-zero'):exact_parent_ratio((1,0), (0,-1),1)
