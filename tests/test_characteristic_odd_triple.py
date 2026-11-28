from pathlib import Path
import numpy as np
import pytest
from compiler.characteristic_odd_triple import prepare, condition, solve
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.current_care_technology import pack
from compiler.integer_count_range import prepare as range_problem
from compiler.two_count_clique_linearization import clique, cross_columns

PACKAGE = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def package():
    if not PACKAGE.is_dir():
        pytest.skip('isolated Linux XOR runtime unavailable')
    return PACKAGE


def test_quadratic_characteristic_identity_for_every_four_bit_mask_triple():
    rows = [[0]*4 for _ in range(4)]
    for bit, (i, j) in enumerate(( (0,1), (0,2), (0,3), (1,2), (1,3), (2,3) )):
        rows[i][j] = rows[j][i] = 1 << bit
    for a in range(16):
        for b in range(16):
            for c in range(16):
                s, u, v = a ^ b ^ c, a ^ c, b ^ c
                cross = 0
                for i, value in enumerate(cross_columns(rows, u)):
                    if v >> i & 1:
                        cross ^= value
                assert clique(rows, a)^clique(rows, b)^clique(rows, c) == clique(rows, s)^cross


def test_fixed_direction_must_be_nonzero_even_not_a_materialized_free_wire():
    B = cube(3)
    g = prepare(B, pack((B.sum(axis=1)//2).astype(np.int64)), [[0, 1, 1, 1]], retained=1)
    for u in (0, 1, 7):
        with pytest.raises(ValueError, match='EVEN'):
            condition(g, u)


def test_native_conditioned_formula_matches_literal_full_care_signatures():
    B = cube(3)
    H = pack((B.sum(axis=1)//2).astype(np.int64))
    g = prepare(B, H, [[0, 1, 1, 1]], retained=1)
    for u in (3, 5, 6):
        m = condition(g, u)
        with NativeXorSolver(m['cnf'], package(), equations=m['equations']) as solver:
            for word in range(128):
                s, v, sel = word & 7, (word >> 3)&7, word >> 6
                a, b, c = s ^ v, s ^ u, s ^ u ^ v
                valid = s.bit_count()%2 == 1 and v.bit_count()%2 == 0 and v not in (0, u) and a < c
                out = H if sel else 0
                for mask in (a, b, c):
                    z = B @ np.asarray([mask >> i & 1 for i in range(3)])
                    out ^= pack((z*(z-1)//2)%2)
                expected = valid and not g['affine'].reduce(H ^ out)[0]
                inputs = [*[(i+1, s >> i & 1) for i in range(3)],
                          *[(m['v_literals'][i], v >> i & 1) for i in range(3)], (m['selectors'][0], sel)]
                assumptions = [i if bit else -i for i, bit in inputs]
                assert solver.solve_for(1, assumptions) == expected


def test_conditional_teacher_recovers_three_actual_counts_not_the_characteristic_wire():
    B = cube(8)
    forms = [[0, 1, 1, 1, 0, 0, 0, 0, 0]]
    new = [[0]+[int(i in axes) for i in range(8)] for axes in ((3,4,5), (3,6,7), (4,6,7))]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    H = np.bitwise_xor.reduce(np.asarray([(A @ f)//2 for f in [*forms,*new]]), axis=0)^B[:, 0]
    masks = [sum(v << i for i,v in enumerate(f[1:])) for f in new]
    g = prepare(B, pack(H), forms, retained=1, at_most=False, collapse_old=False)
    result = solve(g, range_problem(B), masks[0]^masks[2], package(), seconds=8, range_seconds=1)
    assert result['point'] is not None
    assert result['point']['physical_count_outputs'] == 4
    assert result['point']['full_range_and_carry_verified']


def test_old_geometry_classes_merge_only_with_affine_phase_and_keep_coefficient_variants():
    B = cube(3)
    H = pack((B.sum(axis=1)//2).astype(np.int64))
    forms = [[0, 1, 1, 1], [1, -1, 1, 1]]
    g = prepare(B, H, forms, retained=3, at_most=True)
    q = g['old_class_quotient']
    assert q['original_forms'] == 2 and q['nonzero_classes'] == 1
    assert q['complete_care_class_phases_verified']
    assert len(q['coefficient_variants_retained_for_polish'][0]['variants']) == 2
    with pytest.raises(ValueError, match='AT-MOST'):
        prepare(B, H, forms, retained=1, at_most=False)


def test_campaign_teacher_builder_and_direction_grammar_execute_without_server_state():
    from scripts.probe_characteristic_odd_triple import teacher_target, directions
    B = cube(3)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    forms = [[0, 1, 1, 1], [1, -1, 1, 1]]
    expected = pack((((B.sum(axis=1)//2)^((1-B[:,0]+B[:,1]+B[:,2])//2))^B[:,0]^B[:,-1]))
    assert teacher_target(B, A, forms) == expected
    state = dict(n=3, payload=dict(forms=forms), fields=[dict(form=f) for f in forms])
    grammar = list(directions(state))
    assert {u for u, _ in grammar} == {3, 5, 6}
    assert len(grammar) == len({u for u, _ in grammar})
