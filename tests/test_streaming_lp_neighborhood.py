import numpy as np
import pytest
from scripts.repair_streaming_lp_neighborhood import rounded_neighborhood


def test_small_correction_box_targets_strictly_better_maximum():
    center,cap=rounded_neighborhood([2.1,-3.2,0],1.1,3,10)
    assert center.tolist()==[2,-4,0] and cap==7
    _,cap=rounded_neighborhood([2.,-3.],1,8,5)
    assert cap==4


@pytest.mark.parametrize('values,scale,radius',[([np.nan],1,8),([1],3,8),([1],1,17),([1e8],1,8)])
def test_unsafe_or_unbounded_neighborhood_rejected(values,scale,radius):
    with pytest.raises(ValueError):rounded_neighborhood(values,scale,radius,10)


def test_box_cannot_improve_incumbent():
    with pytest.raises(ValueError):rounded_neighborhood([100],1,8,10)
