from pathlib import Path
import numpy as np
import pytest
from compiler.one_new_count_geometry import solve
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack


@pytest.mark.parametrize('outputs', [1, 2])
def test_global_native_count_geometry_with_persistent_symbolic_ranges(outputs):
    package = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'
    if not package.is_dir():
        pytest.skip('isolated Linux native XOR runtime unavailable')
    n = 3*outputs
    B = np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)
    H = B[:, 0].copy()
    for i in range(outputs):
        H ^= B[:, 3*i:3*i+3].sum(axis=1)//2
    problem = prepare(B)
    old = [[0]+[int(i < 3) for i in range(n)]]
    with SymbolicCountRangeOracle(problem) as oracle:
        r = solve(problem, B, pack(H), old, retained=0, at_most=True, new_outputs=outputs,
                  mask_mode='odd', seconds=8, range_seconds=2, backend='native_xor',
                  native_package=package, flatten_native_equations=True, range_oracle=oracle)
    assert r['point'] is not None
    assert r['point']['physical_count_outputs'] == outputs
    assert r['point']['full_integer_range_and_carry_verified']
