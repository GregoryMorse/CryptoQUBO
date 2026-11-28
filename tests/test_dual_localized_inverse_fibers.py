import numpy as np
import pytest
from scripts.search_dual_localized_inverse_fibers import bounded_localization_lp,numerical_dual_order,active_row_mask,optimize_active_rows
import time
from scripts.search_offset_fiber_any_inverse import any_integer_point


def test_dual_ranks_the_real_conflicting_zero_and_release_restores_feasibility():
    gp=pytest.importorskip('gurobipy')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        model,q,zeros=bounded_localization_lp(gp,[[1,0]],[1],[[1,0],[0,1]],env)
        try:
            model.optimize();assert model.Status==gp.GRB.INFEASIBLE
            order,meta=numerical_dual_order(model,zeros)
            assert order[0]==0 and not meta['exact_UNSAT_proved']
            model.remove(zeros[0]);model.update();model.optimize()
            assert model.SolCount and q.X[0]>=1-1e-9 and abs(q.X[1])<1e-9
        finally:model.dispose()


def test_localized_ANY_retains_fixed_zeros_and_rejects_corrupt_feature_rows():
    pytest.importorskip('gurobipy')
    point,meta=any_integer_point([[1,0]],[1],[[0,1]],[(0,)],[1,0],3,fixed_zeroF=[[0,1]])
    assert point is not None and point[0]>=1 and point[1]==0
    assert meta['arithmetic_selector_variables']==1 and meta['emitted_QUBO_auxiliary_bits']==0
    point,_=any_integer_point([[1,0]],[1],[[0,1]],[(0,)],[1,0],3,fixed_zeroF=[[1,0]])
    assert point is None
    with pytest.raises(ValueError):any_integer_point([[1,0]],[1],[[0,1]],[(0,)],[1,0],1,fixed_zeroF=[[.5,0]])
    with pytest.raises(ValueError):any_integer_point([[1,0]],[1],[[0,1]],[(0,)],[1,0],1,fixed_zeroF=[[1]])


def test_omitted_rows_are_added_instead_of_being_pruned():
    gp=pytest.importorskip('gurobipy')
    F=np.asarray([[1,0],[0,1]],dtype=np.int8);bounds=np.asarray([0,1],dtype=np.int8)
    active=np.asarray([True,False])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        model,q,zeros=bounded_localization_lp(gp,F[active],bounds[active],[[1,0]],env)
        try:
            # Force the initial point to violate the omitted row.
            model.setObjective(q[1],gp.GRB.MINIMIZE)
            meta=optimize_active_rows(gp,model,q,F,bounds,active,time.monotonic()+5)
            assert meta['added_rows']==1 and active.all()
            assert meta['all_saved_master_rows_satisfied'] and q.X[1]>=1-1e-9
        finally:model.dispose()
    with pytest.raises(ValueError):active_row_mask(F,bounds,[np.nan,0])
