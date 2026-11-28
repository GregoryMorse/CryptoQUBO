import numpy as np
from scripts.probe_conditioned_parent_quadratic_lift import (
    reconstruct_circuit_farkas,recover_integer_farkas,verify_integer_farkas)


def test_exact_row_kernel_recovers_a_ray_beyond_small_denominator_rounding():
    huge = 10000019
    matrix = np.asarray([[1,0],[0,1],[1,huge]],dtype=np.int64)
    rhs = np.asarray([1,1,0])
    ray = np.asarray([-1/huge,-1,1/huge])
    assert recover_integer_farkas(matrix,rhs,2,ray) is None
    proof = reconstruct_circuit_farkas(matrix,rhs,2,ray)
    weights = [0]*3
    for i,w in proof['weights']:
        weights[i] = w
    assert weights == [-1,-huge,1] and verify_integer_farkas(matrix,rhs,2,weights)


def test_mismatched_row_order_cannot_produce_a_certificate():
    matrix = np.asarray([[1,0],[0,1],[1,2]],dtype=np.int64)
    assert reconstruct_circuit_farkas(matrix,[1,1,0],2,[1,1,-1]) is None
