import numpy as np
import pytest
from scripts.polish_streaming_fixed_leaf import features
from scripts.solve_prime_chart_direct_ilp import build_model


def test_direct_physical_lp_then_integer_control_has_no_kernel_box():
    gp=pytest.importorskip('gurobipy')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        words=list(range(8));zeros=[0,1,2,7]
        _,Z=features(zeros,3);_,F=features(words,3)
        h=np.asarray([int(w not in zeros)for w in words])
        model,q,maximum,multiplier=build_model(env,Z,F,h,3)
        with model:
            model.Params.TimeLimit=5;model.optimize()
            assert model.Status==gp.GRB.OPTIMAL and abs(maximum.X-3)<1e-8
            assert multiplier==0  # The explicit all-zero anchor fixes the constant.
            q.vtype=gp.GRB.INTEGER;model.setObjective(0);model.optimize()
            assert model.Status==gp.GRB.OPTIMAL
            result=np.rint(q.X).astype(np.int64)
            assert not np.any(Z.astype(np.int64)@result)
            assert np.all(F.astype(np.int64)@result>=h)
