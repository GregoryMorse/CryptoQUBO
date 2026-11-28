from pathlib import Path
from itertools import combinations
import numpy as np
import pytest
from compiler.one_new_count_geometry import geometry
from compiler.quadratic_native_xor import NativeXorSolver
from compiler.current_care_technology import pack


@pytest.mark.parametrize('outputs', [4, 5])
@pytest.mark.parametrize('mode', ['odd', 'unrestricted'])
def test_every_small_sorted_mask_set_matches_the_original_care_identity(outputs, mode):
    package = Path(__file__).resolve().parents[1]/'tool_envs/cryptominisat_20261026'
    if not package.is_dir():
        pytest.skip('isolated Linux native XOR runtime unavailable')
    n = 4 if mode == 'odd' else 3
    B = np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)
    H = pack(B[:, :3].sum(axis=1)//2)
    g = geometry(B, H, [[0, 1, 1, 1]+([0] if n == 4 else [])], 0, new_outputs=outputs,
                 native_equations=True, at_most=True, mask_mode=mode)
    allowed = [w for w in range(1 << n) if mode == 'unrestricted' or w.bit_count() % 2]
    with NativeXorSolver(g['cnf'], package, equations=g['native_xor_equations']) as solver:
        for masks in combinations(allowed, outputs):
            high = 0
            for mask in masks:
                S = B@np.asarray([mask >> i & 1 for i in range(n)])
                high ^= pack((S*(S-1)//2) % 2)
            expected = not g['affine'].reduce(H ^ high)[0]
            assumptions = [(o*n+i+1)*(1 if mask >> i & 1 else -1)
                           for o, mask in enumerate(masks) for i in range(n)]
            assert solver.solve_for(1, assumptions) == expected
