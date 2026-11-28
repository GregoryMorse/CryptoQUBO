import itertools
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.feature_group_benders import TradeCNF, search, validate_trade
from compiler.count_relation_ports import GroupProblem
from compiler.current_care_technology import pack


@pytest.mark.parametrize('rows', [2, 4, 6])
def test_every_selected_feature_subset_matches_literal_group_parity(rows):
    rng = np.random.default_rng(2279+rows)
    V = rng.integers(0, 4, size=(rows, 6), dtype=np.int64)
    problem = TradeCNF(V)
    problem.add_trade(list(range(rows)))
    with Solver(name='m22', bootstrap_with=problem.clauses) as solver:
        for word in range(64):
            columns = [i for i in range(6) if word >> i & 1]
            groups = {}
            for row in V:
                key = tuple(row[i] for i in columns)
                groups[key] = groups.get(key, 0) ^ 1
            literal = any(groups.values())
            assert solver.solve(assumptions=[i+1 if word >> i & 1 else -i-1 for i in range(6)]) == literal


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_joint_master_finds_multicount_relation_with_unrestricted_old_phase():
    B = cube(8)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(3)]
    wires = [[0]+[int(i == j) for i in range(8)] for j in (6, 7)]
    S = [B[:, 2*j]+B[:, 2*j+1] for j in range(3)]
    H = ((S[0]//2)&(S[1]//2))^(S[2]//2)^B[:, 6]^B[:, 7]
    result = search(B, pack(H), forms, wires, wire_count=1, seconds=3)
    assert result['point'] is not None
    assert result['point']['full_care_identity_verified']
    assert result['declared_group_budget'] == 128


def test_master_native_negative_is_not_mislabeled_independent_certificate():
    B = cube(8)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(3)]
    wires = [[0]+[int(i == j) for i in range(8)] for j in (0, 1)]
    result = search(B, pack(B[:, 6]&B[:, 7]), forms, wires, seconds=3)
    assert result['point'] is None
    assert result['status'] == 'feature_master_native_UNSAT_NOT_independently_certified'


def test_large_group_budget_is_explicit_not_a_silent_default_guard_raise():
    B = cube(8)
    keys = np.arange(256, dtype=np.int64)
    with pytest.raises(ValueError, match='declared class budget'):
        GroupProblem(B, pack(B[:, 0])).solve(keys)
    p = GroupProblem(B, pack(B[:, 0]), maximum_groups=256).solve(keys)
    assert p['point'] is not None
    with pytest.raises(ValueError):
        validate_trade(B, pack(B[:, 0]), [0, 1])


def test_matching_cut_rejects_source_and_only_literal_even_group_subsets():
    rng = np.random.default_rng(2282)
    V = rng.integers(0, 4, size=(10, 7), dtype=np.int64)
    V[:, 0] = np.repeat(np.arange(5) % 4, 2)
    m = TradeCNF(V)
    cut = m.add_matching_trade(list(range(10)), [0])
    assert cut['clauses_added'] == 1
    assert sorted(r for p in cut['paired_original_rows'] for r in p) == list(range(10))
    with Solver(name='m22', bootstrap_with=m.clauses) as solver:
        assert not solver.solve(assumptions=[1, *[-i for i in range(2, 8)]])
        for word in range(128):
            accepted = solver.solve(assumptions=[i+1 if word >> i & 1 else -i-1 for i in range(7)])
            if accepted:
                continue
            selected = [i for i in range(7) if word >> i & 1]
            group_parities = {}
            for row in V:
                key = tuple(row[i] for i in selected)
                group_parities[key] = group_parities.get(key, 0) ^ 1
            assert not any(group_parities.values())


def test_four_counts_without_a_readout_bank_is_an_explicit_distinct_family():
    B = cube(8)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(4)]
    target = pack(np.prod(B, axis=1))
    r = search(B, target, forms, [], count_count=4, wire_count=0, seconds=3)
    assert r['point'] is not None and r['required_counts'] == 4
    assert not r['wire_forms'] and r['declared_group_budget'] == 256
