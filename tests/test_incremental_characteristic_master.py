from pathlib import Path
from contextlib import nullcontext
import numpy as np
import pytest
from compiler.characteristic_odd_triple import prepare
from compiler.incremental_characteristic_master import build, search
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.integer_count_range import prepare as prepare_range
from compiler.current_care_technology import pack

PACKAGE = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'


def package():
    if not PACKAGE.is_dir():
        pytest.skip('isolated Linux XOR runtime unavailable')
    return PACKAGE


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_every_small_symbolic_characteristic_assignment_has_exact_original_signature():
    B = cube(3)
    H = pack((B.sum(axis=1)//2).astype(np.int64))
    g = prepare(B, H, [[0, 1, 1, 1]], retained=1)
    m = build(g)
    with NativeXorSolver(m['cnf'], package(), equations=m['equations']) as solver:
        for word in range(1024):
            s, u, v, sel = word & 7, (word >> 3)&7, (word >> 6)&7, word >> 9
            a, b, c = s ^ v, s ^ u, s ^ u ^ v
            valid = s.bit_count()%2 == 1 and not u.bit_count()%2 and not v.bit_count()%2 and a < b < c
            out = H if sel else 0
            for mask in (a, b, c):
                S = B @ np.asarray([mask >> i & 1 for i in range(3)])
                out ^= pack((S*(S-1)//2)%2)
            expected = valid and not g['affine'].reduce(H ^ out)[0]
            inputs = [*zip(m['s'], [s >> i & 1 for i in range(3)]),
                      *zip(m['u'], [u >> i & 1 for i in range(3)]),
                      *zip(m['v'], [v >> i & 1 for i in range(3)]), (m['selectors'][0], sel)]
            assert solver.solve_for(1, [x if y else -x for x, y in inputs]) == expected


@pytest.mark.parametrize('symbolic_range', [False, True])
def test_conditioned_native_teacher_recovers_three_counts_and_all_free_phase(symbolic_range):
    B = cube(8)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    old = [[0, 1, 1, 1, 0, 0, 0, 0, 0]]
    new = [[0]+[int(i in axes) for i in range(8)] for axes in ((3,4,5), (3,6,7), (4,6,7))]
    H = np.bitwise_xor.reduce(np.asarray([(A @ f)//2 for f in old+new]), axis=0)^B[:,0]
    masks = sorted(sum(v << i for i,v in enumerate(f[1:])) for f in new)
    g = prepare(B, pack(H), old, retained=1, at_most=False, collapse_old=False)
    runtime = package()
    problem = prepare_range(B)
    from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
    with (SymbolicCountRangeOracle(problem) if symbolic_range else nullcontext(None)) as oracle:
        r = search(g, problem, runtime, seconds=8, forced_direction=masks[0]^masks[-1],
                   range_seconds=2, range_oracle=oracle)
    assert r['point'] is not None
    assert r['point']['full_range_and_carry_verified']
    assert r['point']['physical_count_outputs'] == 4
