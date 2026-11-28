from pathlib import Path
import numpy as np
import pytest
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.weighted_range_cnf import WeightedRangeCNF
from compiler.one_new_count_geometry import solve
from compiler.one_new_count_geometry import geometry
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack

PACKAGE = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'


def package():
    if not PACKAGE.is_dir():
        pytest.skip('isolated Linux XOR runtime unavailable')
    return PACKAGE


def test_native_signed_XOR_definitions_preserve_all_original_gate_assignments():
    c = WeightedRangeCNF(3)
    u = c.xor(-1, 2)
    v = c.xor(u, -3)
    h = c.conjunction(v, 2)
    with NativeXorSolver(c, package()) as solver:
        for word in range(8):
            a, b, d = [(word >> i) & 1 for i in range(3)]
            assumptions = [i+1 if word >> i & 1 else -i-1 for i in range(3)]
            expected = ((1-a)^b^(1-d))&b
            assert solver.solve_for(1, [*assumptions, h if expected else -h]) is True
            assert solver.solve_for(1, [*assumptions, -h if expected else h]) is False
        assert solver.accum_stats()['original_CNF_clauses_retained']


def test_native_global_two_mask_control_keeps_full_integer_and_carry_replay():
    B = np.asarray([[w >> i & 1 for i in range(6)] for w in range(64)], dtype=np.int64)
    forms = [[0, 1, 1, 0, 0, 0, 0]]
    H = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5]))
    r = solve(prepare(B), B, H, forms, retained=1, new_outputs=2, seconds=5,
              backend='native_xor', native_package=package())
    assert r['point'] is not None and r['point']['full_integer_range_and_carry_verified']
    assert r['SAT_accumulated_stats']['redundant_native_XOR_definitions'] > 0


@pytest.mark.parametrize('outputs', [2, 3])
def test_direct_native_geometry_equals_legacy_CNF_for_every_small_mask_assignment(outputs):
    from pysat.solvers import Solver
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)], dtype=np.int64)
    forms = [[0, 1, 1, 0]]
    H = pack(B[:, 0]&B[:, 2])
    legacy = geometry(B, H, forms, 1, new_outputs=outputs)
    direct = geometry(B, H, forms, 1, new_outputs=outputs, native_equations=True)
    with Solver(name='m22', bootstrap_with=legacy['cnf'].clauses) as reference, NativeXorSolver(
            direct['cnf'], package(), equations=direct['native_xor_equations']) as native:
        for word in range(1 << (3*outputs)):
            assumptions = [i+1 if word >> i & 1 else -i-1 for i in range(3*outputs)]
            expected = reference.solve(assumptions=assumptions)
            assert native.solve_for(1, assumptions) == expected
        assert native.accum_stats()['legacy_XOR_tree_NOT_materialized']
