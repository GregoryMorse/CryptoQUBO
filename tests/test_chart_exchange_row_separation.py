from types import SimpleNamespace
import time

import numpy as np
import pytest

from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_square_chart_exchanges import (violated_rows, separated_lp,
    coefficient_neighborhood_bounds)


def test_integer_neighborhood_bounds_are_small_integral_and_cap_limited():
    lower,upper = coefficient_neighborhood_bounds([2.4,-3.1,0],4,1)
    assert tuple(lower) == (1,-4,-1)
    assert tuple(upper) == (4,-2,1)
    with pytest.raises(ValueError,match='outside'):
        coefficient_neighborhood_bounds([9],4,1)
    with pytest.raises(ValueError,match='finite'):
        coefficient_neighborhood_bounds([float('nan')],4,1)


def test_separation_adds_new_rows_and_integer_gate_is_exact():
    _bits,matrix = features(range(4),2)
    margins = np.array([0,1,1,0])
    deficit,rows = violated_rows(matrix,margins,[0,0,0,0],{1})
    assert deficit == 1 and rows == (2,)
    assert violated_rows(matrix,margins,[1,1,-2,0],set(),exact=True) == (0,())
    assert violated_rows(matrix,margins,[0,0,0,0],{1,2}) == (1,())


def test_lazy_lp_cannot_accept_a_subset_feasible_but_globally_invalid_point():
    pytest.importorskip('gurobipy')
    _bits,matrix = features(range(4),2)
    margins = np.array([0,1,1,0])
    q = SimpleNamespace(X=None)
    class FakeModel:
        Params = SimpleNamespace(TimeLimit=None)
        Status = 2
        SolCount = 1
        def __init__(self):
            self.points = iter(([0,0,0,0],[1,1,-2,0]))
            self.added = []
        def optimize(self):
            q.X = np.asarray(next(self.points),dtype=float)
        def addMConstr(self,rows,_q,_sense,rhs):
            self.added.append((rows,rhs))
    model = FakeModel()
    active = set()
    result = separated_lp(model,q,matrix,margins,active,time.monotonic()+1)
    assert result['full_cube_feasible']
    assert result['separation_rounds'] == 2
    assert active == {1,2}
    assert len(model.added) == 1


def test_lazy_lp_timeout_without_a_point_is_not_infeasibility():
    pytest.importorskip('gurobipy')
    model = SimpleNamespace(Params=SimpleNamespace(TimeLimit=None),Status=9,SolCount=0,optimize=lambda:None)
    result = separated_lp(model,SimpleNamespace(X=None),np.zeros((1,1)),np.ones(1),set(),time.monotonic()+1)
    assert result['lp_status'] == 9
    assert not result['full_cube_feasible']
