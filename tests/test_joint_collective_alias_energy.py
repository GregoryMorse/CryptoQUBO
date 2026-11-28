import numpy as np
import pytest
from scripts.probe_joint_collective_alias_energy import install_energy_choices
from scripts.audit_joint_collective_incumbent import prefix_coverage


def test_full_alias_coverage_is_independent_of_chosen_window():
    case=dict(modulus=32,width=2,right_offset=1,right_weights=(2,4))
    assert prefix_coverage(case,[0,1])==dict(covered=2,expected=2,missing=[],selected=[0,1])
    assert prefix_coverage(case,[0])['missing']==[3]


def test_joint_selected_energy_uses_existing_primal_and_chooses_zero_option():
    gp=pytest.importorskip('gurobipy')
    try:env=gp.Env(params={'OutputFlag':0,'ThreadLimit':1})
    except gp.GurobiError:pytest.skip('licensed native solver required')
    with env,gp.Model('joint_alias_energy_control',env=env) as model:
        model.Params.OutputFlag=0;model.Params.TimeLimit=2;model.Params.Threads=1
        q=model.addMVar(1,lb=1,ub=1)
        selectors,energies=install_energy_choices(model,q,[(1,2)],[[np.asarray([[1],[1]]),np.asarray([[0],[0]])]],[1])
        q.Start=[1];model.optimize()
        assert model.SolCount and abs(model.ObjVal)<1e-8 and selectors[2].X>.5 and abs(energies[0].X)<1e-8


def test_fractional_primal_is_not_truncated_when_initializing_selected_energies():
    gp=pytest.importorskip('gurobipy')
    try:env=gp.Env(params={'OutputFlag':0,'ThreadLimit':1})
    except gp.GurobiError:pytest.skip('licensed native solver required')
    with env,gp.Model('fractional_warm_primal',env=env) as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;q=model.addMVar(1,lb=.5,ub=.5)
        _,energies=install_energy_choices(model,q,[(1,)],[[np.asarray([[1],[1]])]],[.5])
        model.update();assert energies[0].Start==.5
