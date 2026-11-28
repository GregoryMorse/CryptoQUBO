import copy
import numpy as np
import pytest
from compiler.bridge_band_oracle import verify_cut,BridgeBandOracle
from compiler.lazy_count_band_master import learn
from compiler.bridge_count_band import verify_centered_form


def test_exact_anchor_inside_contradiction_does_not_need_floating_optimization():
    Z=np.asarray([[-1],[1]],dtype=np.int64)
    proof=dict(anchor=1,inside_rows=[0],weights=[[0,-1],[5,-1]],exact_right_hand_sum=-2)
    assert verify_cut(Z,proof)['all_coefficients_cancel_exactly']
    bad=copy.deepcopy(proof);bad['weights'][0][1]=1
    with pytest.raises(ValueError):verify_cut(Z,bad)
    bad=copy.deepcopy(proof);bad['inside_rows']=[]
    with pytest.raises(ValueError):verify_cut(Z,bad)


def test_licensed_oracle_and_cap_free_bridge_recover_exact_controls():
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
    except gp.GurobiError as error:
        pytest.skip('licensedGurobi unavailable:'+str(error))
    with env:
        oracle=BridgeBandOracle(env,np.asarray([[-1],[1]],dtype=np.int64))
        try:
            r=oracle.query([1,0],seconds=1)
            assert r['status']=='exact_bridge_band_label_cut'
        finally:oracle.close()
        B=np.asarray([[w>>j&1 for j in range(6)]for w in range(64)],dtype=np.int64)
        target=((B.sum(axis=1)>=2)&(B.sum(axis=1)<=4)).astype(np.int64)
        oracle=BridgeBandOracle(env,2*B-1)
        try:
            assert oracle.query(target,seconds=1)['status']=='continuous_bridge_anchor_survivor_NOT_cell'
        finally:oracle.close()
        r=learn(B,target,env,family='bridge',coefficient_cap=None,seconds=5,initial_sides=2)
        assert r['form']is not None
        assert verify_centered_form(B,target,r['form'])
