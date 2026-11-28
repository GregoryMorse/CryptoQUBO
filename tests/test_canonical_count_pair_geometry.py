from itertools import combinations,product
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.one_new_count_geometry import geometry
from compiler.canonical_count_pair_geometry import build,solve
from compiler.current_care_technology import pack
from compiler.two_count_clique_linearization import clique,pair_rows,cross_columns


def fixture(n=6):
    B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    H=(B[:,:3].sum(axis=1)//2)^(B[:,3:6].sum(axis=1)//2)
    g=geometry(B,pack(H),[[0]+[int(i<3) for i in range(n)]],0,at_most=True,native_equations=True)
    return g


def test_known_two_pair_geometry_is_lifted_with_all_output_costs_charged():
    g=fixture();result=solve(g,[3,24],rank=2,retained=0,backend='cnf',seconds=4)
    assert result['point'] is not None
    assert result['point']['charged_count_outputs']==4
    assert result['point']['actual_geometry_replayed_without_free_H']


def test_rank_one_nonzero_and_zero_sum_models_match_literal_all_even_anchors():
    n=4;B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    old=[[0,1,1,1,0]];template=geometry(B,pack(B[:,:3].sum(axis=1)//2),old,0,at_most=True,native_equations=True)
    rows=pair_rows(template['q'],n);even=[v for v in range(16) if not v.bit_count()%2]
    for zero in (False,True):
        expected=set()
        for u in (3,12,15):
            for d in even:
                value=0
                for i,col in enumerate(cross_columns(rows,u)):
                    if d >> i & 1:value^=col
                if not zero:value^=clique(rows,u)^cross_columns(rows,u)[0]
                expected.add(value)
        if zero:expected.add(0)
        for target in sorted({0,template['wanted'],*expected}):
            g=dict(template,wanted=target)
            m=build(g,[3,12],rank=1,retained=0,zero_sum=zero);c=m['cnf']
            for literals,rhs in m['equations']:
                signal=-c.truth
                for x in literals:signal=c.xor(signal,x)
                c.add([signal if rhs else -signal])
            with Solver(name='m22',bootstrap_with=c.clauses) as engine:actual=engine.solve()
            assert actual==(target in expected)


def test_zero_sum_known_dependent_difference_pair_is_not_lost():
    n=4;B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    H=(B[:,[0,1,2]].sum(axis=1)//2)^(B[:,[0,1,3]].sum(axis=1)//2)
    g=geometry(B,pack(H),[[0,1,1,1,0]],0,at_most=True,native_equations=True)
    r=solve(g,[3],rank=1,retained=0,zero_sum=True,backend='cnf',seconds=3)
    assert r['point'] is not None and r['point']['differences']==[3,3]


def test_unsupported_output_cost_and_dependent_direction_basis_fail_closed():
    g=fixture()
    with pytest.raises(ValueError):build(g,[3,24],rank=4,zero_sum=True,retained=0)
    with pytest.raises(ValueError):build(g,[3,3],rank=2)
