import numpy as np
from compiler.count_relation_ports import GroupProblem, cut_pairs, search
from compiler.grouped_affine_carry import solve
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_prepared_group_solver_matches_original_exact_algorithm():
    B = cube(4)
    H = B[:, 0] & B[:, 1] ^ B[:, 2]
    p = GroupProblem(B, pack(H))
    for keys in (B[:, 3], 2*B[:, 0]+B[:, 1]):
        a = p.solve(keys)
        b = solve(B, pack(H), [(int(k),) for k in keys])
        assert (a['point'] is not None) == (b['point'] is not None)


def test_trade_cut_table_matches_literal_group_parities_for_every_pair():
    B = cube(3)
    V = np.column_stack((B, B[:, 0] ^ B[:, 1]))
    counts = B.sum(axis=1)
    rows = [0, 1, 2, 3]
    answer = cut_pairs(V, counts, rows)
    for i in range(V.shape[1]):
        for j in range(V.shape[1]):
            groups = [4*int(counts[r])+2*int(V[r, i])+int(V[r, j]) for r in rows]
            expected = any(groups.count(k) % 2 for k in set(groups))
            assert answer[i, j] == expected


def test_any_local_truth_table_is_found_without_restricting_to_count_bits():
    B = cube(5)
    count = B[:, :3].sum(axis=1)
    H = ((count == 3) & (B[:, 3] | B[:, 4])).astype(np.int64)
    forms = [[0, 1, 1, 1, 0, 0]]
    wires = [[0]+[int(i == j) for j in range(5)] for i in range(5)]
    result = search(B, pack(H), forms, wires, seconds=4)
    assert result['positives']
    for p in result['positives']:
        A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
        S = A @ p['count_form']
        V = [A @ f for f in p['wire_forms']]
        keys = 4*S+2*V[0]+V[1]
        table = p['table']
        actual = np.asarray([table[str(int(k))] for k in keys]) ^ ((A @ p['phase']) & 1)
        assert np.array_equal(actual, H)


def test_row_trades_exclude_all_pairs_when_grouping_cannot_recover_target():
    B = cube(6)
    H = np.prod(B, axis=1)
    forms = [[0, 1, 1, 1, 0, 0, 0]]
    wires = [[0]+[int(i == j) for j in range(6)] for i in range(6)]
    result = search(B, pack(H), forms, wires, seconds=4)
    assert result['complete_iterator'] and not result['positives']
    assert result['learned_row_trades'] > 0


def test_two_count_blocks_allow_an_arbitrary_coupled_relation_without_readout_ports():
    B = cube(6)
    a, b = B[:, :3].sum(axis=1), B[:, 3:].sum(axis=1)
    H = ((a == 3) & (b >= 2)).astype(np.int64) ^ B[:, 0]
    forms = [[0, 1, 1, 1, 0, 0, 0], [0, 0, 0, 0, 1, 1, 1]]
    wires = [[0]+[int(i == j) for j in range(6)] for i in range(6)]
    result = search(B, pack(H), forms, wires, seconds=4, count_blocks=2)
    assert result['positives']
    point = result['positives'][0]
    assert len(point['count_forms']) == 2
    assert point.get('count_only') and not point['wire_forms']


def test_trade_batch_filter_handles_sixteen_count_groups_not_only_four():
    B = cube(4)
    counts = 4*(B[:, 0]+B[:, 1])+(B[:, 2]+B[:, 3])
    rows = [0, 1, 6, 9, 14, 15]
    answer = cut_pairs(B, counts, rows)
    for i in range(4):
        for j in range(4):
            keys = [4*int(counts[r])+2*int(B[r, i])+int(B[r, j]) for r in rows]
            assert answer[i, j] == any(keys.count(k) % 2 for k in set(keys))
