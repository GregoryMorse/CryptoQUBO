import numpy as np
import pytest
from scripts.certify_supported_offset_obstruction import integer_obstruction


def test_integer_weighted_row_certificate_and_nonnegative_gap_control():
    F=np.asarray([[1,0,0],[0,1,0]]);b=[1,1];Z=np.asarray([[1,1,0]])
    proof=integer_obstruction(F,b,Z,[1,1],[-1])
    assert proof['weighted_coefficients']==(0,0,0) and proof['strict_integer_gap']==2
    no=integer_obstruction(F,b,np.zeros((0,3)),[1,1],[])
    assert no['strict_integer_gap']<=0
    with pytest.raises(ValueError):integer_obstruction(F,b,Z,[-1,1],[-1])
    with pytest.raises(ValueError):integer_obstruction(F,b,Z,[.5,1],[-1])
    with pytest.raises(ValueError):integer_obstruction(F,b,Z,[2**41,1],[-1])
    large=integer_obstruction(F,b,Z,[1,1],[-1],cap=2106)
    assert large['strict_integer_gap']==2 and large['coefficient_cap']==2106
    with pytest.raises(ValueError):integer_obstruction(F,b,Z,[1,1],[-1],cap=4097)
