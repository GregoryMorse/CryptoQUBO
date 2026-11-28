from pathlib import Path
import sys
import numpy as np
import pytest
from compiler.count_parity_coset_range import prepare,verify_form,enumerate_forms,sparse_three_plus_even_helper
from compiler.integer_count_range import _prepare_affine
from compiler.streamed_count_context import PROFILE


def cube_problem(n):
    B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    p=_prepare_affine(np.column_stack((np.ones(len(B),dtype=np.int64),B)))
    p['profile']=PROFILE
    return p


def test_coset_accepts_a_valid_adjustment_even_when_representative_weight_is_too_large():
    p=prepare(cube_problem(5),[3],31,center=3)
    assert verify_form(p,[0,0,0,1,1,1])==28
    with pytest.raises(ValueError):verify_form(p,[0,1,1,1,1,1])


def test_changed_parity_center_and_noninteger_forms_fail_closed():
    p=prepare(cube_problem(5),[3],31,center=3)
    for f in ([0,1,0,1,1,0],[1,0,0,0,0,0],[0,0,0,1.,1,1]):
        with pytest.raises(ValueError):verify_form(p,f)


def test_sparse_prediction_is_replayed_on_original_integer_rows():
    p=cube_problem(3)
    r=sparse_three_plus_even_helper(p,7)
    assert r['patterns_checked']==24
    for f in r['forms']:
        values=p['A']@np.asarray(f,dtype=np.int64)
        assert np.all((values>=0)&(values<=3))
        assert sum((v%2) << i for i,v in enumerate(f[1:]))==7


def test_joint_gurobi_fit_checks_all_adjustments_not_only_the_bad_representative():
    if sys.platform=='win32':pytest.skip('licensed research-server Gurobi only')
    import gurobipy as gp
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        p=prepare(cube_problem(5),[3],31,center=3)
        r=enumerate_forms(p,env,seconds=3,maximum=1)
        assert r['forms'] and r['parity_masks']==[28]
        p=prepare(cube_problem(6),[3],63)
        r=enumerate_forms(p,env,seconds=3,maximum=1)
        assert not r['forms']
