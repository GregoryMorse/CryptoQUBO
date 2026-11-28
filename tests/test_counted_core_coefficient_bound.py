import numpy as np
import pytest
from scripts.certify_counted_core_coefficient_bound import shifted_obstruction,recover_shifted_dual


def test_COPY_coefficient_shift_changes_exact_bound_not_semantic_rows():
    F=np.asarray([[1,1]],dtype=np.int64);b=np.asarray([1]);Z=np.asarray([[0,1]],dtype=np.int64)
    proof=shifted_obstruction(F,b,Z,(1,),(-1,),(1,1),1)
    assert proof['weighted_coefficients']==(1,0)
    assert proof['rhs']==1 and proof['shifted_rhs']==2
    assert proof['strict_integer_gap']==1
    no_shift=shifted_obstruction(F,b,Z,(1,),(-1,),(0,0),1)
    assert no_shift['strict_integer_gap']==0
    with pytest.raises(ValueError):shifted_obstruction(F,b,Z,(-1,),(-1,),(1,1),1)


def test_shifted_lower_certificate_cannot_ignore_wrong_sign_or_fractional_data():
    F=np.asarray([[1,1]],dtype=np.int64);b=np.asarray([1]);Z=np.asarray([[0,1]],dtype=np.int64)
    assert shifted_obstruction(F,b,Z,(1,),(-1,),(-1,0),1)['strict_integer_gap']==-1
    with pytest.raises(ValueError):shifted_obstruction(F,b,Z,(1,),(-1,),(0.5,0),1)


def test_large_scale_dual_proposals_are_exactly_checked_not_called_proofs_by_scale():
    F=np.asarray([[1,1]],dtype=np.int64);b=np.asarray([1]);Z=np.asarray([[0,1]],dtype=np.int64)
    result=recover_shifted_dual(F,b,Z,np.asarray([1e-4]),np.asarray([-1e-4]),(1,1),1)
    assert result and result[0]['strict_integer_gap']>0 and result[3]>256
    assert recover_shifted_dual(F,b,Z,np.asarray([1e-4]),np.asarray([-1e-4]),(0,0),1) is None


def test_coefficient_bound17_uses_the_same_exact_integer_aggregation():
    F=np.asarray([[1]],dtype=np.int64);b=np.asarray([1]);Z=np.asarray([[0]],dtype=np.int64)
    proof=shifted_obstruction(F,b,Z,(1,),(0,),(0,),17)
    assert proof['weighted_coefficient_l1']==1 and proof['strict_integer_gap']==-16
    with pytest.raises(ValueError):shifted_obstruction(F,b,Z,(1,),(0,),(0,),65)
