import copy
import numpy as np
import pytest
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_residual_encoder_sat_lp import encoder_cnf,probe,verify_probe,source_control


def test_equal_residual_fibres_share_only_the_requested_controller_context():
    groups=((0,4),(1,5),(2,6),(3,7))
    variables,clauses,addresses=encoder_cnf(groups,2,0)
    assert addresses==1 and len(set(variables.values()))==2
    assert variables[0]==variables[1]==variables[2]==variables[3]
    variables,_,addresses=encoder_cnf(groups,2,1)
    assert addresses==2 and variables[0]==variables[2] and variables[0]!=variables[1]
    with pytest.raises(ValueError):encoder_cnf(((0,1),),2,0)


def test_complete_ANY_can_escape_an_impossible_fixed_teacher():
    pytest.importorskip('gurobipy');pytest.importorskip('pysat')
    _,F=features(np.arange(8,dtype=np.uint64),3)
    bounds=np.asarray([0,1,1,0,1,0,0,0],dtype=np.int8)
    groups=((0,),(3,),(5,),(6,7))
    report=probe(F,bounds,groups,8,preferred=(0,3,5,6))
    assert report['status']=='verified_integer_core' and report['exact_conflicts']
    replay=verify_probe(F,bounds,groups,report)
    assert replay['integer_core_verified']
    corrupt=copy.deepcopy(report);corrupt['exact_conflicts'][0]['gap_weights'][0]+=1
    with pytest.raises(ValueError):verify_probe(F,bounds,groups,corrupt)


def test_parity_control_needs_both_exact_Farkas_and_RUP_for_negative():
    pytest.importorskip('gurobipy');pytest.importorskip('pysat')
    _,F=features(np.arange(8,dtype=np.uint64),3)
    bounds=np.asarray([w.bit_count()%2 for w in range(8)],dtype=np.int8)
    groups=tuple((w,) for w in (0,3,5,6))
    report=probe(F,bounds,groups,8)
    assert report['restricted_infeasibility_proved'] and not report['global_infeasibility_proved']
    assert verify_probe(F,bounds,groups,report)['restricted_negative_verified']


def test_existing1024_teacher_is_a_positive_three_context_bit_control():
    pytest.importorskip('gurobipy');pytest.importorskip('pysat')
    case,F,b,groups,warm=source_control()
    report=probe(F,b,groups,12,case['controller_variables'],21,warm)
    assert report['status']=='verified_integer_core'
    assert report['encoder_addresses']==38 and report['semantic_groups']==64
    assert verify_probe(F,b,groups,report)['integer_core_verified']
