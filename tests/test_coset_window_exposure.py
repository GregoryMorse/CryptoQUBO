import numpy as np
import pytest
from scripts.probe_small_digit_coset_windows import window_exposure


def test_window_exposure_filters_false_zeros_and_preserves_old_correct_zero():
    words=np.arange(4,dtype=np.uint64)
    energy=np.asarray([0,1,2,1]);valid=np.asarray([True,False,True,True]);units=np.asarray([1,3,5,7])
    # Bit0=1 has an incorrect word at energy1, so lowering that pattern
    # would create a false zero. Bit0=0 retains the old zero at word0.
    projected=window_exposure(words,energy,valid,units,(0,))
    assert projected['lower_bounds'].tolist()==[0,0]
    assert projected['potential_unit_coverage']==1
    full=window_exposure(words,energy,valid,units,(0,1))
    assert full['lower_bounds'].tolist()==[0,0,-2,-1]
    assert full['potential_unit_coverage']==3
    assert full['old_zero_patterns'].tolist()==[0]
    assert not full['global_infeasibility_proved']


def test_projected_bounds_are_valid_for_every_exact_raw_assignment():
    words=np.arange(8,dtype=np.uint64);energy=np.asarray([0,1,3,2,2,1,2,1])
    valid=np.asarray([True,False,True,True,False,False,True,True]);units=np.arange(8)
    for axes in ((0,),(1,2),(0,1,2)):
        result=window_exposure(words,energy,valid,units,axes)
        labels=sum((((words>>np.uint64(a))&1).astype(np.int64)<<j) for j,a in enumerate(axes))
        assert np.all(energy+result['lower_bounds'][labels]>=(~valid).astype(np.int64))
    with pytest.raises(ValueError,match='distinct'):window_exposure(words,energy,valid,units,(0,0))
    with pytest.raises(ValueError,match='gap'):window_exposure(words,np.zeros(8),valid,units,(0,))
