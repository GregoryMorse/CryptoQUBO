import gurobipy as gp
from scripts.solve_active_native_chart import solve,replay
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def test_active_LP_recovers_known_small_prime_and_audits_the_full_cube():
    chart=compile_shared_inverse_leaf(13)
    chart['mapped_source_zero_words']=chart['verification']['all_zero_words']
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:record=solve(chart,env,seconds=5)
    assert record['candidate']is not None and replay(record)['integer_full_cube_positive']
    assert record['complete_cube_assignments']==32


def test_active_LP_exact_negative_is_not_just_a_numeric_status():
    chart=dict(modulus=2,variables=3,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],mapped_source_zero_words=[1,2,4,7])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:record=solve(chart,env,seconds=5)
    assert record['status']=='exact_fixed_code_infeasible'
    assert replay(record)['exact_fixed_code_negative']


def test_strict_source_code_negative_does_not_mean_semantic_infeasibility():
    # Constant valid residue labels allow every state. Requiring ONLY the
    # four odd-parity states as zeros cannot be done by a nonnegative QUBO.
    chart=dict(modulus=2,target=1,variables=3,auxiliary_bits=3,left_offset=1,right_offset=1,
        left_weights=[0,0,0],right_weights=[0,0,0],mapped_source_zero_words=[1,2,4,7])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        strict=solve(chart,env,seconds=5,exact_source_code=True)
        semantic=solve(chart,env,seconds=5)
    assert strict['status']=='exact_fixed_code_infeasible'
    assert replay(strict)['exact_fixed_code_negative']
    assert semantic['candidate']is not None
