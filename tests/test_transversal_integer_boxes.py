import numpy as np
import pytest
from scripts.recover_transversal_integer_boxes import coefficient_box,normalized_point_source


def test_small_box_includes_every_allowed_rounding_and_respects_original_coefficient_cap():
    point=np.asarray([-4.,-1.5,-.2,0.,.2,1.5,4.]);lo,hi=coefficient_box(point,1.5,1,6)
    assert np.all(lo>=-6) and np.all(hi<=6) and np.all(hi-lo<=3)
    assert np.all(lo<=np.clip(np.floor(1.5*point),-6,6))
    assert np.all(hi>=np.clip(np.ceil(1.5*point),-6,6))
    assert lo[3]==-1 and hi[3]==1


def test_unbounded_or_empty_integer_boxes_rejected_not_reported_as_chart_UNSAT():
    for point,scale,radius,cap in (([float('nan')],1,1,4),([1],3,1,4),([1],1,5,4),([100],2,1,4)):
        with pytest.raises(ValueError):coefficient_box(point,scale,radius,cap)


def test_only_full_cube_numeric_points_are_eligible_and_the_explicit_zero_chart_is_retained():
    data=dict(format='cryptoqubo.regularized-fixed-modular-polish.v1',selected_zero_words=[1,2],
        records=[dict(numeric_coefficients=[1,2],numeric_audit={'status':'violated'}),
                 dict(numeric_coefficients=[3,4],numeric_audit={'status':'verified'})])
    normalized=normalized_point_source(data)
    assert normalized['best_numeric_chart']==[1,2] and normalized['best_numeric_coefficients']==[3,4]
    assert normalized['best_numeric_bound']==4
    with pytest.raises(ValueError):normalized_point_source(dict(data,records=data['records'][:1]))


def test_a_verified_box_report_reuses_its_real_chart_without_reverting_integer_incumbent():
    data=dict(format='cryptoqubo.transversal-expanded-integer-box.v1',selected=[3,5],
        box_center_numeric_coefficients=[1.5,-2.],coefficients=[3,-4],left_offset=7)
    result=normalized_point_source(data)
    assert result['best_numeric_chart']==[3,5] and result['best_numeric_bound']==2
    assert result['coefficients']==[3,-4] and result['left_offset']==7
