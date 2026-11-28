from itertools import combinations,product
import sys
import pytest
from compiler.count_class_wing_geometry import prepare as classes
from compiler.count_wing_rank_factor import prepare,build,_build,solve,certify_exclusion,matrix_factors,greedy_point
from compiler.two_count_clique_linearization import pair_rows,cross_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def fixture():
    n=6;q=[1 << i for i,_ in enumerate(combinations(range(n),2))]
    p=classes(q,n,[],0,[3,12],16)
    return p,prepare(p)


def test_even_complement_and_mixed_columns_match_original_geometry():
    p,t=fixture()
    assert t['rows']==2 and t['cols']==3
    assert len(BinarySpan((*p['basis'],*t['even_basis'])).basis)==5
    assert all(v.bit_count()%2==0 for v in t['even_basis'])


def test_rank_one_solver_matches_every_small_target_matrix():
    # An injective 2x2 measurement image: exact rank1, rank2 and zero controls.
    for target in range(16):
        p=dict(rows=2,cols=2,columns=[1,2,4,8],target=target,image_rank=4,
            target_outside_full_mixed_image=False)
        # Original replay is exercised separately below; use the encoded model
        # directly to exhaust all left/right factors for an independent truth test.
        m=build(p,1);c=m['cnf']
        for literals,rhs in m['equations']:
            value=-c.truth
            for x in literals:value=c.xor(value,x)
            c.add([value if rhs else -value])
        from pysat.solvers import Solver
        with Solver(name='m22',bootstrap_with=c.clauses) as engine:actual=engine.solve()
        expected=any(sum(((a >> i & 1)&(b >> j & 1)) << (2*i+j) for i in range(2) for j in range(2))==target
                     for a,b in product(range(4),repeat=2))
        assert actual==expected


def test_two_factors_use_canonical_rref_without_losing_any_small_matrix():
    for target in range(16):
        p=dict(rows=2,cols=2,columns=[1,2,4,8],target=target,image_rank=4,target_outside_full_mixed_image=False)
        m=build(p,2);c=m['cnf']
        for literals,rhs in m['equations']:
            value=-c.truth
            for x in literals:value=c.xor(value,x)
            c.add([value if rhs else -value])
        from pysat.solvers import Solver
        with Solver(name='m22',bootstrap_with=c.clauses) as engine:assert engine.solve()


def test_original_wing_factor_positive_replays_nontrivial_care_quotient():
    p,t=fixture()
    u=p['basis'][0];d=t['even_basis'][0];v=0
    for i,col in enumerate(cross_columns(p['rows'],u)):
        if d >> i & 1:v^=col
    p['wanted']=v;t=prepare(p)
    assert t['target']!=0
    r=solve(t,1,backend='cnf',seconds=3)
    assert r['status']=='exact_binary_rank_factor_found' and r['wing_factors']


def test_rank_allocation_guard_stays_bounded():
    _,t=fixture()
    with pytest.raises(ValueError):build(t,5)


@pytest.mark.skipif(sys.platform=='win32',reason='independent Linux RUP backend')
def test_independent_rank_one_exclusion_is_rup_replayed_not_just_solver_status():
    p=dict(rows=2,cols=2,columns=[1,2,4,8],target=9,image_rank=4,target_outside_full_mixed_image=False)
    result=certify_exclusion(p,1,seconds=3)
    assert result['status']=='independently_RUP_certified_binary_rank_exclusion'
    p['target']=3
    assert certify_exclusion(p,1,seconds=3)['status']=='rank_independent_proof_budget_NOT_exclusion'


def test_all_two_by_three_matrices_have_exact_rank_decompositions():
    for word in range(64):
        factors=matrix_factors(word,2,3);rows=[word&7,word >> 3]
        assert len(factors)==len(BinarySpan(tuple(rows)).basis)
        replay=0
        for l,r in factors:
            for i in range(2):
                if l >> i & 1:replay^=r << (3*i)
        assert replay==word


def test_greedy_matrix_point_stays_in_literal_measurement_space():
    p,t=fixture();u=p['basis'][0];d=t['even_basis'][0];value=0
    for i,col in enumerate(cross_columns(p['rows'],u)):
        if d >> i & 1:value^=col
    p['wanted']=value;t=prepare(p)
    r=greedy_point(t)
    assert r['matrix_word'] is not None and r['rank_upper_bound']>=1


def test_independent_proof_profile_does_not_raise_native_search_limits():
    _,p=fixture()
    assert build(p,2)['cnf'].maximum==60000
    assert _build(p,2,maximum_variables=180000)['cnf'].maximum==180000
    with pytest.raises(ValueError):_build(p,2,maximum_variables=500000)
