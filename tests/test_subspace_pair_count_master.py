from pathlib import Path
import sys
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.subspace_pair_count_master import build,solve
from compiler.one_new_count_geometry import geometry
from compiler.integer_count_range import prepare
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.current_care_technology import pack
from compiler.two_count_clique_linearization import clique,pair_rows


def fixture(pairs=2):
    n = pairs*3
    B = np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)],dtype=np.int64)
    H = np.zeros(len(B),dtype=np.int64)
    for j in range(pairs):
        H ^= B[:,3*j:3*j+3].sum(axis=1)//2
    old = [[0]+[int(i < 3) for i in range(n)]]
    g = geometry(B,pack(H),old,0,at_most=True,native_equations=True)
    return B,H,g


def expand_equations(model):
    c = model['cnf']
    for literals,rhs in model['equations']:
        signal = -c.truth
        for literal in literals:
            signal = c.xor(signal,literal)
        c.add([signal if rhs else -signal])
    return c


@pytest.mark.parametrize('pairs',[2,3])
def test_symbolic_subspace_contains_known_four_and_six_count_witness(pairs):
    _,_,g = fixture(pairs)
    basis = [3 << (3*j) for j in range(pairs)]
    model = build(g,basis,pairs=pairs,retained=0,required_coordinate=0)
    assumptions = []
    for j,anchor in enumerate(model['anchors']):
        mask = 4 << (3*j)
        assumptions.extend(x if mask >> i & 1 else -x for i,x in enumerate(anchor))
    for j,coords in enumerate(model['direction_coordinates']):
        assumptions.extend(x if i == j else -x for i,x in enumerate(coords))
    c = expand_equations(model)
    with Solver(name='m22',bootstrap_with=c.clauses) as engine:
        assert engine.solve(assumptions=assumptions)
        assignment = {abs(v):int(v > 0) for v in engine.get_model()}
    masks = [sum((assignment[abs(x)]^int(x < 0)) << i for i,x in enumerate(row)) for row in model['masks']]
    rows = pair_rows(g['q'],g['n'])
    actual = 0
    for mask in masks:
        actual ^= clique(rows,mask)
    assert actual == g['wanted']


def test_independent_cnf_backend_and_range_oracle_return_full_care_positive():
    B,H,g = fixture()
    p = prepare(B)
    with SymbolicCountRangeOracle(p) as oracle:
        r = solve(g,p,[3,24],backend='cnf',pairs=2,retained=0,seconds=10,
                  range_oracle=oracle,required_coordinate=0)
    assert r['point'] is not None
    actual = np.zeros(len(B),dtype=np.int64)
    A = np.column_stack((np.ones(len(B),dtype=np.int64),B))
    for f in r['point']['count_forms']:
        values = A@np.asarray(f,dtype=np.int64)
        assert np.all((values >= 0)&(values <= 3))
        actual ^= values//2
    actual ^= (A@np.asarray(r['point']['phase'],dtype=np.int64))&1
    assert np.array_equal(actual,H)


def test_native_backend_agrees_with_independent_cnf_positive():
    package = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'
    if sys.platform == 'win32' or not package.is_dir():
        pytest.skip('isolated Linux native XOR runtime unavailable')
    B,_,g = fixture()
    p = prepare(B)
    with SymbolicCountRangeOracle(p) as oracle:
        r = solve(g,p,[3,24],package,pairs=2,retained=0,seconds=10,
                  range_oracle=oracle,required_coordinate=0)
    assert r['point'] is not None and r['point']['full_integer_range_and_carry_verified']


def test_dependent_or_odd_difference_basis_is_rejected():
    _,_,g = fixture()
    for basis in ([3,3],[1],[0]):
        with pytest.raises(ValueError):
            build(g,basis)


def test_free_odd_singleton_is_not_subject_to_the_even_pair_envelope_obstruction():
    _,_,g = fixture(3)
    model = build(g,[3,24],pairs=2,retained=0,unpaired=1)
    assumptions = []
    for j,row in enumerate(model['anchors']):
        mask = 4 << (3*j)
        assumptions.extend(x if mask >> i & 1 else -x for i,x in enumerate(row))
    assumptions.extend(x if 448 >> i & 1 else -x for i,x in enumerate(model['singleton']))
    for j,row in enumerate(model['direction_coordinates']):
        assumptions.extend(x if i == j else -x for i,x in enumerate(row))
    c = expand_equations(model)
    with Solver(name='m22',bootstrap_with=c.clauses) as engine:
        assert engine.solve(assumptions=assumptions)
    assert model['description']['new_count_outputs'] == 5
    assert model['description']['odd_unpaired_states'] == 1
