"""Independent dyadic valuation routing tests (not a unit-inverse test)."""
from itertools import product

import pytest

from sat_qubo.dyadic_routed_valuation import (
    compile_routed_valuation_leaf, valuation_route,
)
from sat_qubo.dyadic_valuation_leaf import (
    decode, energy, free_unit_leaf, metrics, verify_all_valuation_witnesses,
    verify_valuation_components, witness,
)
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('q,t', [(1,1), (1,3), (2,2), (3,1), (3,2)])
@pytest.mark.parametrize('bounded', [False, True])
def test_full_cube_against_all_semantic_pairs(q, t, bounded):
    parent = free_unit_leaf(q)
    # Exercise reciprocal odd retargets, swaps AND nontrivial phase routes.
    route = [(i%2, 3 if i%2 else 1) for i in range(t+1)]
    leaf = compile_routed_valuation_leaf(parent, t, route=route,
                     target_unit=-3, bounded_fanout=bounded)
    proof = verify_valuation_components(leaf)
    covered = set()
    m = leaf['modulus']
    for bits in product((0,1), repeat=leaf['variables']):
        value = energy(leaf, bits)
        assert value >= 0
        if value == 0:covered.add(decode(leaf,bits))
    assert covered == {(a,b) for a in range(m) for b in range(m) if a*b%m==leaf['target']}
    assert proof['valid_semantic_pairs'] == verify_all_valuation_witnesses(leaf) == len(covered)


@pytest.mark.parametrize('p,t,expected_gates', [(128,1,6),(256,2,17),(512,1,10)])
def test_shareable_columns_are_not_allocated(p,t,expected_gates):
    parent = compile_shared_inverse_leaf(p)
    route, cost = valuation_route(parent,t)
    leaf = compile_routed_valuation_leaf(parent,t,route=route,target_unit=11)
    proof = verify_valuation_components(leaf)
    assert cost == proof['local_product_cells'] == expected_gates
    assert leaf['variables'] == parent['variables'] + 3*t + cost
    assert metrics(leaf)['maxQ'] == 3
    assert verify_all_valuation_witnesses(leaf) == proof['valid_semantic_pairs']


def test_top_valuation_has_a_solver_free_linear_maxq1_family():
    r = 4096; t = r-1
    leaf = compile_routed_valuation_leaf(free_unit_leaf(1),t)
    assert verify_valuation_components(leaf)['complete_polynomial_identity']
    stat = metrics(leaf)
    assert stat['variables'] == 3*t and stat['quadratic_terms'] == 3*t-1
    assert stat['maxQ'] == 1 and stat['max_degree'] <= 4
    assert stat['auxiliary_bits']==0 and not leaf['uniform_linear_unit_inverse_compiler_proved']
    m = leaf['modulus']
    for i in (0,1,17,2048,t-1,t):
        a, b = (3 << i) % m, (5 << (t-i)) % m
        state = witness(leaf,a,b)
        assert decode(leaf,state)==(a,b) and energy(leaf,state)==0


@pytest.mark.parametrize('p', [32,128,512,2048])
def test_polarities_preserve_raw_maxq2_at_the_same_width(p):
    parent=compile_shared_inverse_leaf(p)
    original=compile_routed_valuation_leaf(parent,1,target_unit=7)
    oriented=compile_routed_valuation_leaf(parent,1,target_unit=7,preserve_maxq2=True)
    assert metrics(oriented)['maxQ']<=2
    assert oriented['variables']==original['variables']
    assert verify_valuation_components(oriented)==verify_valuation_components(original)
    assert verify_all_valuation_witnesses(oriented)==2*p


@pytest.mark.parametrize('mutation', ['energy','offset','weight','route','high'])
def test_component_replay_rejects_wrong_certificates(mutation):
    leaf=compile_routed_valuation_leaf(compile_shared_inverse_leaf(128),2)
    if mutation=='energy':leaf['linear'][0]+=1
    if mutation=='offset':leaf['left_offset']^=1
    if mutation=='weight':leaf['right_weights'][0]^=1
    if mutation=='route':leaf['route'][-1][1]=3
    if mutation=='high':leaf['right_weights'][leaf['layout']['right_highs'][0]]^=1
    with pytest.raises(ValueError):verify_valuation_components(leaf)
