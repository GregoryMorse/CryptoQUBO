import itertools
import numpy as np
import pytest
from scripts.search_functional_two_state_parity import geometry,selected_rows,check_rows,finite_case,solve_rows
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.dyadic_terminal_fold_qubo import RIGHT


def test_any_parity_geometry_allows_one_valid_code_without_forcing_both():
    parents=np.asarray(list(itertools.product((0,1),repeat=2)));labels=parents[:,0]^parents[:,1]
    case=geometry(parents,labels);q=tuple(_zero_auxiliary_vector(0,[1,1,1,1],{(0,2):-2,(1,3):-2}))
    selection=parents[:,0]^labels
    assert check_rows(case,q,selection)
    energy=case['matrix']@np.asarray(q)
    assert np.any(energy[case['threshold']==0]>0)
    assert not check_rows(case,[0]*len(q),selection)
    bad=(*q[:-1],-1);assert not check_rows(case,bad,selection)


def test_finite_two_state_decoder_covers_all_units_with_both_valid_codes():
    case=finite_case();assert case['n']==19 and case['d']==17
    assert not np.any(case['matrix']@np.asarray(case['domain']))
    assert all(case['left']) and len(case['left'])==22
    raw=((np.arange(2048,dtype=np.uint64)[:,None]>>np.arange(11,dtype=np.uint64))&1).astype(np.int64)
    low=(np.arange(2048)&255).astype(np.int64);seen=set()
    for code in range(4):
        outputs=np.full((2048,2),0,dtype=np.int64);outputs[:,0]=code&1;outputs[:,1]=(code>>1)&1
        physical=np.column_stack((raw,case['parents'][low,8:],outputs))
        a=(1+physical@np.asarray(case['left']))%4096;b=(1+raw@np.asarray(RIGHT))%4096
        valid=((code&1)^((code>>1)&1))==case['labels'][low]
        assert np.all((a*b%4096==1)==valid)
        seen.update(zip(map(int,a[valid]),map(int,b[valid])))
    assert len(seen)==2048


def test_representative_selection_is_boolean_and_shape_checked():
    case=geometry([[0],[1]],[0,1])
    with pytest.raises(ValueError):selected_rows(case,[0,2])
    with pytest.raises(ValueError):selected_rows(case,[0])
    with pytest.raises(ValueError):geometry([[2]],[0])


def test_licensed_joint_unbounded_model_recovers_two_bit_xor():
    gp=pytest.importorskip('gurobipy')
    case=geometry([[0,0],[1,0],[0,1],[1,1]],[0,1,1,0])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        result=solve_rows(case,env,5,hint=[0,0,1,1])
    assert result['status']=='integer_functional_sat' and result['continuous_coefficients_unbounded']
    assert check_rows(case,result['coefficients'],result['selection'])
