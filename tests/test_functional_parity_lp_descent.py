import numpy as np
from scripts.search_functional_two_state_parity import geometry
from scripts.descent_functional_two_state_parity import valid_energy_columns,cheaper_representatives,normalize_gauge


def test_cheaper_valid_code_updates_reduce_the_same_coefficient_point_deficit():
    case=geometry([[0],[1]],[0,1]);energy=np.asarray([3,100,50,2,60,1,0,200])
    selected=np.asarray([0,0]);updated,valid=cheaper_representatives(case,energy,selected)
    assert valid.tolist()==[[3,0],[2,1]] and updated.tolist()==[1,1]
    assert valid[np.arange(2),updated].sum()<=valid[np.arange(2),selected].sum()


def test_ties_do_not_manufacture_representative_changes_and_gauge_is_global():
    case=geometry([[0],[1]],[0,1]);energy=np.zeros(8)
    choice=np.asarray([0,1]);updated,_=cheaper_representatives(case,energy,choice)
    assert np.array_equal(choice,updated)
    assert normalize_gauge([1,0,1]).tolist()==[0,1,0]
    assert normalize_gauge([0,1,0]).tolist()==[0,1,0]
