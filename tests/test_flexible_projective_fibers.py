from fractions import Fraction
from itertools import combinations
import time

import numpy as np
import pytest

from compiler.projective_qubo import lift_matrix
from compiler.positive_radix_split import alternating_residuals, parallel_split
from scripts.audit_inverse_switch_bound import transported_residual
from scripts.fit_flexible_projective_fibers import exact_real_projection, inverse_fibers, menu_candidates
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.integerize_flexible_leaf import routed_cap_ok
from scripts.optimize_projective_leaf import solve_master


def test_flexible_witness_constraint_does_not_allow_uncovered_minimum():
    pytest.importorskip("pyscipopt")
    # Without the witness disjunction the optimum is (1,1). Requiring one
    # valid representative at zero forces either (0,2) or (2,0).
    F = np.array([[1,1],[1,0],[0,1]],dtype=np.int64)
    rhs = np.array([2,0,0],dtype=np.int64)
    L = np.eye(2,dtype=np.int64)
    Z = np.empty((0,2),dtype=np.int64)
    q = np.array([0,3],dtype=np.int64)
    _, points, _ = solve_master(F,rhs,Z,L,q,3,3,0,witness_menus=(L,))
    assert points[0].tolist() in ([0,2],[2,0])


def test_root_zero_representatives_and_menu_preserve_the_incumbent():
    chart = dict(modulus=3,variables=2,left_offset=1,right_offset=1,
                 left_weights=[1,0],right_weights=[0,1])
    assert inverse_fibers(chart)=={1:[0]}
    F = np.eye(3,dtype=np.int64)
    y = np.array([4.,2.,1.])
    assert menu_candidates([3,7,12],[3],y,F,1)==[3,12]


def test_exact_dual_transport_changes_only_replaced_zero_terms():
    old = np.array([[1,0,0],[0,1,0]],dtype=np.int64)
    beta = np.array([-6,3],dtype=np.int64)
    remainder = np.array([12,-3,8],dtype=np.int64)
    R = remainder+beta@old
    new = np.array([[0,0,1],[1,0,1]],dtype=np.int64)
    assert np.array_equal(transported_residual(R,beta,old,new),remainder+beta.sum()*new)


def test_rational_projection_checks_tighter_grid_after_first_verified_point():
    chart = dict(modulus=3,target=1,variables=3,auxiliary_bits=1,left_offset=1,right_offset=1,
                 left_weights=[1,0,0],right_weights=[0,1,0],coefficients=[1,1,0,-2,0,0,0])
    lift,_ = lift_matrix(3,2)
    oracle = GrayHalfCubeOracle(dict(chart,width=3))
    y = np.array([1.,1.18,-2.18])
    hit = exact_real_projection(chart,2,oracle,y,lift,{0,3},{0,3},time.monotonic()+3)
    assert hit['rational_rounding_scale']>64
    assert Fraction(hit['normalized_pair_cap']) < Fraction(140,64)
    assert hit['full_replay']['assignments']==8
    assert hit['numerator_leaf']['verification']['unit_pairs']==2


def test_selector_coefficient_bounds_cover_both_rounding_directions():
    rng = np.random.default_rng(7)
    n,cap,axes = 8,14,(1,4)
    for _ in range(25):
        h = [int(rng.integers(-cap,cap+1)) for _ in range(n)]
        h[1],h[4] = -2*cap,2*(cap-(n//2+1))
        pairs = []
        for e in combinations(range(n),2):
            b = cap*(1+bool(set(axes).intersection(e)))
            pairs.append(int(rng.integers(-b,b+1)))
        parent = dict(coefficients=[*h,*pairs,0],variables=n,modulus=11,target=1,
                      left_offset=3,right_offset=7,left_weights=[3]*n,right_weights=[7]*n)
        assert routed_cap_ok(parent['coefficients'],n,cap,axes)
        for sign in (-1,1):
            child,_ = parallel_split(parent,axes,rounding_sign=sign)
            assert max(map(abs,child['coefficients']))<=cap
        parent['coefficients'][4] += 1
        assert not routed_cap_ok(parent['coefficients'],n,cap,axes)


def test_euler_sign_bound_exhaustive_on_five_vertices():
    edges = list(combinations(range(5),2))
    for mask in range(1<<len(edges)):
        active = [e for i,e in enumerate(edges) if mask>>i&1]
        signs = alternating_residuals(5,active)
        assert set(signs)==set(active)
        for i in range(5):
            degree = sum(i in e for e in active)
            balance = sum(s for e,s in signs.items() if i in e)
            assert abs(balance)<=(1 if degree%2 else 2)


def test_euler_rounding_stays_within_nearly_half_the_guard_budget():
    n,cap = 18,64
    axes = range(n)
    reserve = (((n-1)//2+1)//2)+1
    h = [2*(cap-reserve)-(i%2) for i in axes]
    pairs = [2*cap-1]*len(list(combinations(axes,2)))
    parent = dict(coefficients=[*h,*pairs,0],variables=n,modulus=67,target=1,
                  left_offset=7,right_offset=9,left_weights=[2]*n,right_weights=[3]*n)
    for sign in (-1,1):
        child,stages = parallel_split(parent,axes,rounding_sign=sign,euler=True)
        assert max(s['disagreement_penalty'] for s in stages)<=reserve
        assert max(map(abs,child['coefficients']))<=cap
