from itertools import product
import numpy as np
import pytest

from scripts.search_fiber_coverage_descent import validate_groups,fiber_minima,audit_integer_core,search


def positive_case():
    return dict(modulus=3,width=3,left_offset=1,right_offset=1,
                left_weights=(1,0,0),right_weights=(0,1,1))


def parity_case():
    return dict(modulus=2,width=3,left_offset=1,right_offset=1,
                left_weights=(1,1,1),right_weights=(0,0,0))


def test_minima_use_groups_and_do_not_demand_all_redundant_zeros():
    groups=((0,),(3,5));pool=(0,3,5)
    selected,mins=fiber_minima(groups,pool,np.array([0.,4.,0.]))
    assert selected==(0,5) and mins==(0.,0.)
    q=(1,1,1,-2,0,0,0) # (a-b)^2+c:zero0,3;word5 valid but notzero.
    audit=audit_integer_core(positive_case(),groups,q)
    assert audit['all_fibers_covered'] and audit['selected_words']==(0,3)


def test_integer_audit_rejects_invalid_zero_missing_fiber_and_noninteger():
    case=positive_case();groups=((0,),(3,5))
    assert audit_integer_core(case,groups,(0,)*7) is None
    assert audit_integer_core(case,groups,(1,1,1,0,0,0,0)) is None
    with pytest.raises(ValueError):audit_integer_core(case,groups,(0.,)*7)


def test_group_guards_are_semantic_and_bounded():
    case=positive_case()
    for groups in ((),((),),((0,),(0,)),((1,),),((8,),)):
        with pytest.raises(ValueError):validate_groups(case,groups)
    with pytest.raises(ValueError):validate_groups(dict(case,width=18),((0,),))


def test_exact_alternating_minimization_inequality_on_finite_cone_points():
    # Exhaustive finite example of the algebraic descent step, independent
    # of any LP tolerance or Gurobi implementation.
    groups=((0,1),(2,3));pool=(0,1,2,3)
    feasible=np.array([p for p in product(range(3),repeat=4) if sum(p)>=3 and p[0]+p[3]>=2],dtype=float)
    for before in feasible:
        chosen,mins=fiber_minima(groups,pool,before)
        after=feasible[np.argmin(feasible[:,chosen].sum(axis=1))]
        _,newmins=fiber_minima(groups,pool,after)
        assert sum(newmins)<=sum(mins)


def test_native_lp_positive_and_nonquadratic_negative_control():
    gp=pytest.importorskip('gurobipy')
    try:
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.start()
    except gp.GurobiError:pytest.skip('licensed native solver required')
    result=search(positive_case(),((0,),(3,5)),seconds=10,restarts=2)
    assert result['global_rows_complete'] and result['global_rows']==8
    assert result['verified_integer_core'] and result['status']=='verified_integer_core'
    assert result['anchor_policy']=='enumerate_representatives_of_first_fiber'
    assert result['proposed_anchor_words']==(0,)
    assert all(step['anchor_word']==0 for step in result['iterations'])
    # Requiring every even-parity word to be zero has the exact cubic
    # parity obstruction. The heuristic must NOT manufacture a positive
    # or relabel its numerical plateau as a global UNSAT certificate.
    negative=search(parity_case(),((0,),(3,),(5,),(6,)),seconds=10,restarts=2)
    assert negative['status']=='unresolved' and negative['verified_integer_core'] is None
    assert not negative['global_UNSAT_claimed']
    assert negative['best_coverage_energy']>1e-6
