import numpy as np
import pytest
from scripts.search_canonical_monotone_pair_lift import canonical_code,field_feasible,fixed_pair_cell


def test_canonical_two_state_identity_and_uniform_second_state_orientation():
    for first in (0,1):
        for derivative in (0,1):
            code0=canonical_code(first,derivative,0);code1=canonical_code(first,derivative,1)
            assert code0&1==code1&1
            assert code0>>1>=code1>>1
            for u in (0,1):
                code=canonical_code(first,derivative,u)
                assert code.bit_count()%2==first^(derivative*u)
                for h in (0,1):
                    expanded=canonical_code(first,derivative,u,h)
                    assert expanded.bit_count()%2==first^(derivative*u)
                    if derivative:assert expanded==code


def test_native_field_filter_and_full_pair_relation_positive_and_orientation_negative():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    X=np.asarray([[a,u] for a in (0,1) for u in (0,1)],dtype=np.int8)
    codes=np.asarray([canonical_code(0,a,u) for a,u in X.tolist()],dtype=np.int8)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        ok,_=field_feasible(env,X,codes,seconds=5);assert ok
        point,_=fixed_pair_cell(env,X,codes,seconds=5)
        assert point and point['integer_cell']
        # Opposite strict00<->01 transitions along the SAME u input cannot
        # both be ground-state transitions of one quadratic output field.
        ok,status=field_feasible(env,X,np.asarray([0,1,1,0],dtype=np.int8),seconds=5)
        assert not ok and status==gp.GRB.INFEASIBLE
