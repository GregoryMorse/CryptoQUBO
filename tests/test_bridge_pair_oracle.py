import copy
import numpy as np
import pytest
from compiler.bridge_pair_oracle import (verify_pair_cut, BridgePairOracle, cut_clause, replay_checkpoint,
    candidate_other_rows, verify_forced_cut)


def toy():
    # a+b=i+j and a-b=k+l. Each a/b separately can reach magnitude4,
    # but |i|,|j|,|k|,|l|<=2 rule out BOTH simultaneous outside signs.
    Z = np.asarray([[1,1,1,1], [1,1,-1,-1], [1,1,1,-1],
                    [1,1,-1,1], [1,-1,1,1], [-1,1,1,1]], dtype=np.int64)
    return Z, np.asarray([0,0,1,1,1,1], dtype=np.int64)


def test_both_exact_branch_proofs_are_needed_and_replayed_without_optimizer():
    Z, _ = toy()
    plus = dict(anchor=0, other=1, other_sign=1, inside_rows=[2,3],
                weights=[[8,-1],[9,-1],[12,-1],[13,-1]], exact_right_hand_sum=-4)
    minus = dict(anchor=0, other=1, other_sign=-1, inside_rows=[4,5],
                 weights=[[10,-1],[11,-1],[12,-1],[19,-1]], exact_right_hand_sum=-4)
    proof = dict(anchor=0, other=1, inside_rows=[2,3,4,5], branches=[plus, minus])
    assert verify_pair_cut(Z, proof)['both_outside_orientations_exhausted']
    for bad in (dict(proof, branches=[plus]), dict(proof, branches=[plus, plus]),
                dict(proof, inside_rows=[2,3])):
        with pytest.raises(ValueError):
            verify_pair_cut(Z, bad)
    bad = copy.deepcopy(proof)
    bad['branches'][1]['exact_right_hand_sum'] = -2
    with pytest.raises(ValueError):
        verify_pair_cut(Z, bad)
    record = dict(kind='pair', certificate=proof)
    labels = list(range(100,106))
    assert cut_clause(Z, labels, record) == [100,101,-102,-103,-104,-105]
    record['learned_clause'] = [100,101,-102,-103,-104,-105]
    header = dict(modulus=32, source_catalog_sha256='catalog', source_fingerprint='leaf', parent_fingerprint='parent',
                  complete_parent_rows=6, old_states=3, master_variables=12, master_clauses=20, parameter_variables=8)
    saved = dict(header, cuts=[record])
    assert replay_checkpoint(Z, labels, saved, header) == [record['learned_clause']]
    with pytest.raises(ValueError, match='source-bound'):
        replay_checkpoint(Z, labels, dict(saved, parent_fingerprint='other-parent'), header)
    corrupted = copy.deepcopy(saved)
    corrupted['cuts'][0]['learned_clause'] = [100,101,-102]
    with pytest.raises(ValueError, match='SAT clause'):
        replay_checkpoint(Z, labels, corrupted, header)
    forced = dict(anchor=0, outside_rows=[0,1], inside_rows=[2,3,4,5], forced_branches=[minus],
                  terminal=dict(anchor=0, directions=[[1,1]], inside_rows=plus['inside_rows'],
                                weights=plus['weights'], exact_right_hand_sum=-4))
    assert verify_forced_cut(Z, forced)['terminal_joint_contradiction_verified']
    assert cut_clause(Z, labels, dict(kind='forced', certificate=forced)) == record['learned_clause']
    bad = copy.deepcopy(forced)
    bad['terminal']['directions'][0][1] = -1
    with pytest.raises(ValueError):
        verify_forced_cut(Z, bad)


def test_pair_candidates_are_only_violated_outside_rows_in_distinct_complement_orbits():
    B = np.asarray([[word >> j & 1 for j in range(4)] for word in range(16)], dtype=np.int64)
    Z = 2*B-1
    labels = np.zeros(16, dtype=np.int64)
    result = candidate_other_rows(Z, labels, np.asarray([-1,-1,-1,-1]), 0, np.arange(16)^15)
    assert result
    assert all(i not in (0,15) and labels[i] == 0 and abs(Z[i] @ np.ones(4)) < 4 for i in result)
    assert all((i^15) not in result for i in result)


def environment():
    gp = pytest.importorskip('gurobipy')
    try:
        env = gp.Env(empty=True)
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
    except gp.GurobiError as error:
        pytest.skip('licensed Gurobi unavailable: '+str(error))
    return env


def test_licensed_oracle_rejects_a_real_two_point_conflict_not_seen_by_one_anchor():
    Z, labels = toy()
    assert max(abs(Z @ np.ones(4))) <= 6
    assert (Z @ np.ones(4))[0] == 4 and np.all(abs((Z @ np.ones(4))[2:]) <= 2)
    with environment() as env:
        oracle = BridgePairOracle(env, Z)
        try:
            result = oracle.query(labels, 0, 1, seconds=1)
            opposite = next(b['certificate'] for b in result['branches'] if b['other_sign'] == -1)
            forced = oracle.query_forced(labels, 0, [opposite], seconds=1)
        finally:
            oracle.close()
    assert result['status'] == 'exact_two_point_bridge_label_cut'
    assert verify_pair_cut(Z, result['certificate'])['both_outside_orientations_exhausted']
    assert forced['status'] == 'exact_forced_direction_bridge_label_cut'
    assert verify_forced_cut(Z, forced['certificate'])['terminal_joint_contradiction_verified']


def test_licensed_oracle_must_not_cut_a_known_integer_bridge():
    B = np.asarray([[word >> i & 1 for i in range(6)] for word in range(64)], dtype=np.int64)
    labels = ((B.sum(axis=1) >= 2) & (B.sum(axis=1) <= 4)).astype(np.int64)
    with environment() as env:
        oracle = BridgePairOracle(env, 2*B-1)
        try:
            result = oracle.query(labels, 0, 1, seconds=1)
            opposite = next(b['certificate'] for b in result['branches'] if b['other_sign'] == -1)
            forced = oracle.query_forced(labels, 0, [opposite], seconds=1)
        finally:
            oracle.close()
    assert result['certificate'] is None
    assert any(b['status'] == 'continuous_branch_survivor_NOT_cell' for b in result['branches'])
    assert forced['certificate'] is None
