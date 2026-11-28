import numpy as np
import json
import pytest
from scripts.solve_prime_chart_direct_ilp import validate_repair_hint,build_model,repair_hint_summary
from scripts.polish_streaming_fixed_leaf import features


def hint():
    # It vanishes on the AND truth graph, but has energy -1 at invalid 110.
    return dict(catalog_sha256='cat',LP_sha256='LP',modulus=3,left_basis=[1],right_basis=[1,2],
                best_sampled_candidate=[0,0,1,-1,0,0,0])


def test_repair_hint_is_not_mistaken_for_a_valid_incumbent():
    _,Z=features([0,1,2,7],3)
    value=validate_repair_hint(hint(),'cat','LP',3,[1],[1,2],Z)
    _,F=features([3],3)
    assert (F.astype(np.int64)@value)[0]==-1


def test_repair_hint_rejects_changed_source_or_selected_zeros():
    _,Z=features([0,1,2,7],3)
    for mutation in(dict(LP_sha256='wrong'),dict(best_sampled_candidate=[0]*6+[1])):
        with pytest.raises(ValueError):
            validate_repair_hint(dict(hint(),**mutation),'cat','LP',3,[1],[1,2],Z)


def test_native_L1_hint_repair_remains_an_unrestricted_integer_model():
    gp=pytest.importorskip('gurobipy')
    _,Z=features([0,1,2,7],3);_,F=features(list(range(8)),3)
    h=np.asarray([int(w not in(0,1,2,7))for w in range(8)])
    original=np.asarray(hint()['best_sampled_candidate'])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        model,q,maximum,_=build_model(env,Z,F,h,3)
        with model:
            q.vtype=gp.GRB.INTEGER;maximum.VType=gp.GRB.INTEGER
            distance=model.addMVar(len(original),lb=0)
            model.addConstr(distance>=q-original);model.addConstr(distance>=original-q)
            model.setObjective(distance.sum());model.update()
            q.Start=original;q.VarHintVal=original;q.VarHintPri=np.ones(len(original),dtype=int)
            model.Params.TimeLimit=5;model.optimize()
            assert model.Status==gp.GRB.OPTIMAL
            value=np.rint(q.X).astype(np.int64)
            assert np.all(F.astype(np.int64)@value>=h)
            assert np.all(Z.astype(np.int64)@value==0)


def test_numpy_hint_metrics_are_JSON_serializable_before_launching_the_solver():
    _,F=features(list(range(8)),3);h=np.asarray([int(w not in(0,1,2,7))for w in range(8)])
    summary=repair_hint_summary(np.asarray(hint()['best_sampled_candidate']),F,h,'source')
    assert summary['known_violations']>0 and summary['is_NOT_a_feasible_incumbent']
    assert json.loads(json.dumps(summary))['physical_score'][0]==1
