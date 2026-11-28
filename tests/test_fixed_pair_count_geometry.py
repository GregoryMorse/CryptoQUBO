from itertools import combinations,product
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.fixed_pair_count_geometry import prepare_bank,scout,build,solve,build_four_pairs
from compiler.two_count_clique_linearization import pair_rows,clique
from compiler.one_new_count_geometry import geometry
from compiler.integer_count_range import prepare
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.current_care_technology import pack


def test_augmented_linear_filter_matches_every_small_anchor_and_old_choice():
    n=4;q=[1 << i for i,_ in enumerate(combinations(range(n),2))]
    rows=pair_rows(q,n);old=[clique(rows,7)]
    bank=prepare_bank(q,n,old,[3,6])
    expected=set()
    for a,b in product(range(1 << n),repeat=2):
        masks=(a,a^3,b,b^6)
        even_xor=0;value=0
        for mask in masks:
            if not mask.bit_count()%2:even_xor^=mask
            value^=clique(rows,mask)
        if not even_xor:
            expected.update((value,value^old[0]))
    for wanted in range(1 << len(q)):
        result=scout(bank,wanted,[0,1],retained=1)
        assert result['linear_feasible']==(wanted in expected)


def fixture():
    n=6
    B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    H=(B[:,:3].sum(axis=1)//2)^(B[:,3:].sum(axis=1)//2)
    old=[[0]+[int(i<3) for i in range(n)]]
    return B,H,geometry(B,pack(H),old,0,at_most=True,native_equations=True)


def test_distinct_fixed_pair_types_are_not_falsely_anchor_sorted():
    _,_,g=fixture()
    # First anchor 32 is larger than second anchor 4.  Their fixed pair
    # types differ, so that perfectly valid labeling must not be removed.
    model=build(g,[24,3],retained=0)
    c=model['cnf']
    for literals,rhs in model['equations']:
        signal=-c.truth
        for x in literals:signal=c.xor(signal,x)
        c.add([signal if rhs else -signal])
    assumptions=[x if mask >> i & 1 else -x for row,mask in zip(model['anchors'],[32,4])
                 for i,x in enumerate(row)]
    with Solver(name='m22',bootstrap_with=c.clauses) as engine:
        assert engine.solve(assumptions=assumptions)
    assert model['description']['all_anchor_null_directions_retained']


def test_linear_pair_master_replays_full_integer_positive():
    B,H,g=fixture();p=prepare(B)
    with SymbolicCountRangeOracle(p) as oracle:
        result=solve(g,p,[3,24],retained=0,seconds=8,range_oracle=oracle,backend='cnf')
    assert result['point'] is not None
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    actual=np.zeros(len(B),dtype=np.int64)
    for form in result['point']['count_forms']:
        values=A@np.asarray(form,dtype=np.int64)
        assert np.all((values>=0)&(values<=3))
        actual^=values//2
    actual^=(A@np.asarray(result['point']['phase'],dtype=np.int64))&1
    assert np.array_equal(actual,H)


def test_invalid_fixed_differences_and_unbounded_filter_are_rejected():
    _,_,g=fixture()
    for differences in ([1],[0],[3]*4):
        with pytest.raises(ValueError):build(g,differences)
    bank=prepare_bank(g['q'],g['n'],g['old'],[3,24])
    with pytest.raises(ValueError):scout(bank,g['wanted'],[0,1],retained=2)


def test_explicit_eight_output_profile_contains_known_four_pair_witness():
    n=12
    B=np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    H=np.zeros(len(B),dtype=np.int64)
    for j in range(4):H^=B[:,3*j:3*j+3].sum(axis=1)//2
    g=geometry(B,pack(H),[[0]+[int(i<3) for i in range(n)]],0,at_most=True,native_equations=True)
    directions=[3 << (3*j) for j in range(4)]
    with pytest.raises(ValueError):build(g,directions,retained=0)
    model=build_four_pairs(g,directions);c=model['cnf']
    for literals,rhs in model['equations']:
        signal=-c.truth
        for x in literals:signal=c.xor(signal,x)
        c.add([signal if rhs else -signal])
    assumptions=[x if (4 << (3*j)) >> i & 1 else -x
        for j,row in enumerate(model['anchors']) for i,x in enumerate(row)]
    with Solver(name='m22',bootstrap_with=c.clauses) as solver:assert solver.solve(assumptions=assumptions)
    assert len(model['masks'])==8
