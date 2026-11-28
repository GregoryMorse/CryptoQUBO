from itertools import product
import gurobipy as gp
import numpy as np
from compiler.integer_count_range import prepare, verify
from compiler.binary_minor_count_range import from_bits
from compiler.count_parity_variant_pool import canonical, enumerate_variants


def test_licensed_variant_pool_matches_all_literal_minor_assignments():
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)], dtype=np.int64)
    p = prepare(B)
    parity = (1, 1, 1)
    expected = {canonical(f) for word in product((0, 1), repeat=4)
                if (f := from_bits(p, parity, word)) is not None}
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        r = enumerate_variants(p, parity, [0, 1, 1, 1], env, seconds=6, maximum_new=16)
    assert {tuple(f) for f in r['forms']} == expected
    assert all(verify(p, parity, f) for f in r['forms'])
    assert r['status'] == 'native_remaining_variants_exhausted_WITH_nogoods_NEEDS_proof'
