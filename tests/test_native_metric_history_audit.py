from copy import deepcopy
import numpy as np
import pytest
from scripts.audit_full_native_coefficients import design
from scripts.audit_native_metric_history import exact_point,audit_repair


def test_independent_monomial_point_check_preserves_all_AND_zeros():
    q=[0,0,3,1,-2,-2,0];Z=design([0,1,2,7],3)
    assert exact_point(q,3,Z,3).tolist()==q
    with pytest.raises(ValueError):exact_point(q[:-1]+[1],3,Z,3)


def test_repair_audit_rechecks_exact_coordinates_and_retained_cut_history():
    source=dict(complete_good_zero_words=[3],native_basis=[[-1,-1,0,2]],invalid_words=[0,1,2])
    q=[-1,-1,0,2]
    d=dict(core_variables=2,base_coefficients=[0,0,0,0],inherited_invalid_words=[0,1,2],invalid_words=[0,1,2],
           cap=2,radius=1,candidates=[dict(coefficients=q,delta_coordinates=[1])],coefficients=q)
    report=audit_repair(d,source,None,q)
    assert report['candidates']==1 and report['all_predecessor_words_preserved']
    corrupt=deepcopy(d);corrupt['candidates'][0]['delta_coordinates']=[0]
    with pytest.raises(ValueError):audit_repair(corrupt,source,None,q)
    corrupt=deepcopy(d);corrupt['inherited_invalid_words']=[0,1]
    with pytest.raises(ValueError):audit_repair(corrupt,source,None,q)
