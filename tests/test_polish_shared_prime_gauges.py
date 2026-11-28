from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, complement_shared_leaf, metrics, shared_inverse_portfolio, shared_leaf_rank,
)
from scripts.polish_shared_prime_gauges import best_gauge


def test_gauge_census_agrees_with_direct_symbolic_substitution():
    # Exact nonnegative (1 + x - y - 2z)^2 with asymmetric offsets.
    point = dict(modulus=11,target=1,variables=3,auxiliary_bits=0,
                 left_offset=3,right_offset=4,left_weights=(1,4,8),right_weights=(7,1,3),
                 coefficients=_zero_auxiliary_vector(1,[3,-1,0],{(0,1):-2,(0,2):-4,(1,2):4}))
    _,audit = best_gauge(point,chunk=3)
    optimum = min((shared_leaf_rank(complement_shared_leaf(point,w)),w) for w in range(8))
    assert (audit['new_rank'],audit['gauge']) == optimum
    assert audit['examined'] == 8


def test_unit61_regauged_primary_and_original_adapter_are_both_accessible():
    leaf = compile_shared_inverse_leaf(61)
    assert (leaf['variables'],leaf['auxiliary_bits'],metrics(leaf)['maxQ']) == (17,0,113)
    assert leaf['verification']['unit_pairs'] == 60
    adapter = shared_inverse_portfolio(include_adapter_variants=True)[61]
    assert any(metrics(x)['maxQ']==147 and x['variables']==17 for x in adapter.values())
