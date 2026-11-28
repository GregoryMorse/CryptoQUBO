from itertools import product, combinations
import numpy as np
from compiler.current_care_technology import pack
from compiler.short_parity_product_synthesis import encode, solve
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def test_six_input_XOR3_product_is_synthesized_without_QUBO_coefficient_search():
    B = np.asarray(list(product(range(2), repeat=6)), dtype=np.int64)
    cols = list(map(pack, B.T)); affine = BinarySpan(((1 << len(B))-1, *cols))
    quadratic = [affine.reduce(cols[i] & cols[j])[0] for i, j in combinations(range(6), 2)]
    old = [affine.reduce(cols[i] & cols[j])[0] for i in range(3) for j in range(3, 6)]
    result = solve(encode(quadratic, old, 6, [1 << i for i in range(6)], fix_all=True), seconds=3)
    assert result['witness'] is not None
    left, right = result['witness']['root_indices']
    a = np.bitwise_xor.reduce(B[:, left], axis=1)
    b = np.bitwise_xor.reduce(B[:, right], axis=1)
    target = sum(B[:, i]*B[:, j] for i in range(3) for j in range(3, 6)) % 2
    assert not affine.reduce(pack(a*b) ^ pack(target))[0]
    assert len(result['witness']['selected']) == 9
