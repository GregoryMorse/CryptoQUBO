from itertools import product
import numpy as np
import pytest

from scripts.search_dictionary_support_feedback import unique_readout_certificate, exact_support_distance


@pytest.mark.parametrize('m,V,scales', [
    (7, [[1, 0], [0, 1]], [1, 1]),
    (7, [[1, 1], [2, 2]], [1, 1]),
    (8, [[1, 0], [0, 4]], [1, 4]),
    (8, [[1, 2]], [1, 2]),
    (8, [[2, 0], [0, 4]], [2, 4]),
    (8, [[2, 4], [0, 0]], [2, 4]),
])
def test_unique_support_readouts_match_exhaustive_residue_parameter_fibers(m, V, scales):
    V = np.asarray(V, dtype=np.int64)
    report = unique_readout_certificate(V, scales, m)
    fibers = {}
    for weights in product(*(range(m // s) for s in scales)):
        key = tuple(V @ np.asarray(weights) % m)
        fibers[key] = fibers.get(key, 0) + 1
    assert len(set(fibers.values())) == 1
    assert set(fibers.values()) == {report['distinct_readout_solutions_per_feasible_target']}
    assert report['readouts_unique'] == (max(fibers.values()) == 1)


def test_support_cut_does_not_eliminate_strict_supersets():
    target = {0, 2}
    for use in product((0, 1), repeat=4):
        assert (exact_support_distance(use, target) == 0) == ({i for i, bit in enumerate(use) if bit} == target)
    assert exact_support_distance([1, 1, 1, 0], target) == 1


def test_incorrect_coordinate_period_is_rejected():
    with pytest.raises(ValueError, match='exact column periods'):
        unique_readout_certificate(np.array([[2]], dtype=np.int64), [1], 8)


def test_feedback_master_reproduces_a_known_smaller_full_cube_leaf(tmp_path):
    from scripts.search_dictionary_support_feedback import run, replay
    parent = dict(modulus=3, target=1, variables=3, auxiliary_bits=0,
                  left_offset=0, right_offset=0, left_weights=[1, 1, 1],
                  right_weights=[1, 1, 1], coefficients=[-1, -1, -1, 1, 1, 1, 1])
    report = run(parent, tmp_path / 'feedback.json', seconds=8, iterations=4)
    assert report['status'] == 'independently_integer_verified_smaller_leaf'
    assert report['candidate']['variables'] == 1
    assert replay(report)['verified_positive']


def test_dyadic_checkpoint_roundtrip_preserves_exact_dictionary_identity(tmp_path):
    import json
    from scripts.search_dictionary_support_feedback import run, replay
    parent = dict(modulus=8, target=1, variables=3, auxiliary_bits=0,
                  left_offset=1, right_offset=1, left_weights=[2, 4, 4],
                  right_weights=[2, 4, 4], coefficients=[0] * 7)
    output = tmp_path / 'dyadic.json'
    report = run(parent, output, seconds=8, iterations=4)
    saved = json.loads(output.read_bytes())
    assert replay(saved) == report['independent_replay']
    assert saved['candidate']['variables'] == 2


def test_exact_conflict_fallback_catches_three_bit_parity_without_an_auxiliary():
    import gurobipy as gp
    from scripts.search_dictionary_support_feedback import recover_fixed_code_conflict
    from scripts.probe_small_NAE_merge_charts import cube
    from scripts.probe_exact_signed_trit_two_state_cell import verify_farkas
    chart=dict(modulus=2,variables=3,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],mapped_source_zero_words=[1,2,4,7])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:record=recover_fixed_code_conflict(chart,env)
    _,F,_,valid=cube(chart)
    assert record['exact_farkas']is not None
    assert verify_farkas(record['exact_farkas'],F,(~valid).astype(np.int64),chart['mapped_source_zero_words'])


def test_conflict_fallback_does_not_call_a_feasible_cube_infeasible():
    import gurobipy as gp
    from scripts.search_dictionary_support_feedback import recover_fixed_code_conflict
    chart=dict(modulus=8,variables=2,left_offset=1,right_offset=1,
        left_weights=[2,4],right_weights=[2,4],mapped_source_zero_words=[0,1,2,3])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:record=recover_fixed_code_conflict(chart,env)
    assert record['feasibility_status']==2 and record['exact_farkas']is None


def test_source_cube_screen_finds_parity_conflict_without_a_solver():
    from scripts.search_dictionary_support_feedback import fixed_code_cube_conflict
    from scripts.probe_small_NAE_merge_charts import cube
    from scripts.probe_exact_signed_trit_two_state_cell import verify_farkas
    chart=dict(modulus=2,variables=3,left_offset=0,right_offset=0,
        left_weights=[1,1,1],right_weights=[1,1,1],mapped_source_zero_words=[1,2,4,7])
    report=fixed_code_cube_conflict(chart)
    _,F,_,valid=cube(chart)
    assert report['exact_farkas']is not None and not report['Sidon_condition_imposed']
    assert verify_farkas(report['exact_farkas'],F,(~valid).astype(np.int64),chart['mapped_source_zero_words'])


def test_source_cube_screen_preserves_harmless_planes():
    from scripts.search_dictionary_support_feedback import fixed_code_cube_conflict
    chart=dict(modulus=8,variables=3,left_offset=1,right_offset=1,
        left_weights=[2,4,4],right_weights=[2,4,4],mapped_source_zero_words=list(range(8)))
    assert fixed_code_cube_conflict(chart)['exact_farkas']is None


def test_attained_global_prime_bound_avoids_an_unnecessary_reduction_search(tmp_path):
    from scripts.search_dictionary_support_feedback import run,replay
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
    report=run(compile_shared_inverse_leaf(13),tmp_path/'bound13.json',seconds=5)
    assert report['status']=='exact_prime_variable_lower_bound_already_attained_by_parent'
    assert report['prime_geometry_global_variable_lower_bound']==5
    assert replay(report)['exact_semantic_support_family_cuts_replayed']>0
