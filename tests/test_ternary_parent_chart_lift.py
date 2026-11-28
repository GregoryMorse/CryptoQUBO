import itertools

import numpy as np
import pytest

from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER
from scripts.ternary_parent_chart_lift import ParentChartLift
from scripts.search_ternary729_joint_lift_cell import prefix_table
from scripts.polish_ternary243_parent_portfolio import full_leaf_score


@pytest.fixture(scope='module')
def cell():
    return ParentChartLift(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)


def test_incumbent_adapter_reproduces_actual_prefix_not_row_index_assumptions(cell):
    inputs,target,_features,_groups=prefix_table()
    assert {tuple(row):int(t) for row,t in zip(cell.inputs,cell.target)}=={tuple(row):int(t) for row,t in zip(inputs,target)}
    assert cell.matrix.shape==(1024,137) and len(cell.groups)==162
    assert not np.any(cell.matrix@np.asarray(cell.prefix_q))
    assert full_leaf_score(TERNARY243_MERGED_CORRECTION_CELL)==(16,85,289)
    assert full_leaf_score(TERNARY243_MERGED_CORRECTION_CELL)==tuple(cell.parent[k] for k in ('max_abs_coefficient','nonzero_coefficients','coefficient_l1'))


@pytest.mark.parametrize('labels',[(0,)*15,tuple(i%3 for i in range(15))])
def test_affine_child_radices_cover_all486_units_with_no_zero_weight_states(cell,labels):
    lo,left,ro,right=cell.child_radices(labels)
    bits,_matrix,valid,_groups=cell.decoder_table(labels);covered=set()
    for row in bits[valid]:
        for j,k in itertools.product((0,1),repeat=2):
            original=(*map(int,row[:9]),j,k)
            rbits=(*original,*map(int,row[9:]))
            x=(lo+sum(w*b for w,b in zip(left,original)))%729
            y=(ro+sum(w*b for w,b in zip(right,rbits)))%729
            assert x*y%729==1;covered.add((x,y))
    assert len(covered)==486 and all(left) and all(right)


def test_constant_zero_does_not_get_promoted_as_a_child(cell):
    assert cell.verify_and_extend((0,)*137,(0,)*15) is None


def test_unverified_parent_and_overlarge_state_budget_are_rejected():
    with pytest.raises(AssertionError):
        ParentChartLift((0,)*79,TERNARY243_MERGED_CORRECTION_DECODER)
    with pytest.raises(ValueError):
        ParentChartLift(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER,4)
