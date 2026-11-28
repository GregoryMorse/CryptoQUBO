import itertools

import numpy as np
import pytest

from sat_qubo.affine_boolean_chart import (
    integer_affine_boolean_forms,unimodular_single_coordinate_forms,
)


def test_full_cube_has_only_constants_projections_and_complements():
    bits=np.asarray(list(itertools.product((0,1),repeat=3)))
    forms,proof=integer_affine_boolean_forms(bits)
    expected={(0,0,0,0),(1,0,0,0)}
    for i in range(3):
        row=[0]*4;row[i+1]=1;expected.add(tuple(row))
        row=[1,0,0,0];row[i+1]=-1;expected.add(tuple(row))
    assert set(forms)==expected
    assert proof['enumerated_binary_output_assignments']==16
    assert proof['coefficient_bound_assumed'] is False
    assert unimodular_single_coordinate_forms(bits)[0]==[]


def test_restricted_six_state_chart_recovers_nontrivial_shears_exactly():
    bits=np.asarray([row for row in itertools.product((0,1),repeat=3)
                     if row[0]+row[1]-row[2] in (0,1)])
    forms,proof=integer_affine_boolean_forms(bits)
    assert (0,1,1,-1) in forms
    oracle={coeff for coeff in itertools.product(range(-2,3),repeat=4)
            if np.all(np.isin(coeff[0]+bits@np.asarray(coeff[1:]),(0,1)))}
    assert set(forms)==oracle
    changes,_=unimodular_single_coordinate_forms(bits)
    assert (0,(1,2),(1,-1),0) in changes
    assert proof['all_integer_affine_forms_on_supplied_chart_enumerated']


def test_duplicates_do_not_change_interpolation_or_completeness():
    bits=np.asarray(list(itertools.product((0,1),repeat=2)))
    assert integer_affine_boolean_forms(np.vstack((bits,bits)))[0]==integer_affine_boolean_forms(bits)[0]


def test_rank_deficiency_and_unsafe_width_are_not_reported_complete():
    with pytest.raises(ValueError,match='full affine rank'):
        integer_affine_boolean_forms([[0,0],[1,1]])
    with pytest.raises(ValueError,match='width'):
        integer_affine_boolean_forms(np.zeros((1,11)))
    with pytest.raises(ValueError,match='Boolean rows'):
        integer_affine_boolean_forms([[0,2],[1,0],[0,0]])


def test_twelve_port_budget_is_explicit_and_interpolation_is_complete():
    bits=np.vstack((np.zeros((1,12),dtype=int),np.eye(12,dtype=int)))
    with pytest.raises(ValueError,match='width'):
        integer_affine_boolean_forms(bits)
    forms,proof=integer_affine_boolean_forms(bits,maximum_width=12)
    assert len(forms)==8192
    assert proof['enumerated_binary_output_assignments']==8192
    assert all(set(form[0]+bits@np.asarray(form[1:]))<={0,1} for form in forms)
    assert proof['all_integer_affine_forms_on_supplied_chart_enumerated']
