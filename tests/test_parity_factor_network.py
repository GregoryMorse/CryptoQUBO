from itertools import product
import numpy as np
from compiler.parity_factor_network import ParityPool, construct, best_exchange
from compiler.current_care_technology import pack
from compiler.zero_chart_dyadic_lift import energy


def physical_forms(n):
    return [[0]+[int(i == j) for j in range(n)] for i in range(n)]


def test_both_nonfree_parity_factors_have_explicit_globally_positive_helpers():
    B = np.asarray(list(product(range(2), repeat=6)), dtype=np.int64)
    pool = ParityPool(B, physical_forms(6))
    network = construct(pool, [(7, 56, pool.zero_index)])
    assert network['physical_output_cost'] == 3 and network['genuine_auxiliary_outputs'] == 2
    assert [b['decoder_mask'] for b in network['blocks']] == [[0], [0], [1]]
    for parent in range(64):
        target = ((parent & 7).bit_count() % 2)*((parent & 56).bit_count() % 2)
        zero = []
        for out in range(8):
            E = energy(network['coefficients'], 9, parent | (out << 6))
            assert E >= 0
            if not E:
                zero.append(out)
        assert len(zero) == 1 and zero[0] >> 2 == target


def test_anchoring_recovers_three_to_two_and_never_makes_a_virtual_XOR_free():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    pool = ParityPool(B, physical_forms(5))
    # a=x0^x1^x2^d,b=d^e,z=d -> virtual inputs parity(x0,x1,x2),e.
    chosen = pool.choices([(7 ^ 8, 8 ^ 16)], 3, float('inf'))
    network = construct(pool, chosen)
    assert network['physical_output_cost'] == 2 and network['genuine_auxiliary_outputs'] == 1
    old = [pack((B[:, i]*B[:, 3]) ^ (B[:, i]*B[:, 4]) ^ (B[:, 3]*B[:, 4])) for i in range(3)]
    result = best_exchange(B, old, physical_forms(5), seconds=5)
    assert result['best_variable_gain'] == 1


def test_parity_helpers_are_reused_across_multiple_factor_cells():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    pool = ParityPool(B, physical_forms(5))
    network = construct(pool, [(7, 8, pool.zero_index), (7, 16, pool.zero_index)])
    # One shared parity3 helper,then TWO semantic products. Not two copies.
    assert network['physical_output_cost'] == 3 and network['genuine_auxiliary_outputs'] == 1
    target = (B[:, :3].sum(axis=1) % 2)*(B[:, 3] ^ B[:, 4])
    assert network['output_truth'] == pack(target)
