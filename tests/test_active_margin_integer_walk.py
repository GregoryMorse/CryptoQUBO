"""Lattice repair must preserve its exact deterministic coordinate checks."""

import time

import numpy as np

from compiler.active_margin_integer_walk import repair_walk


def test_walk_finds_a_pair_move_and_respects_fixed_equalities():
    # The midpoint is not feasible. Only both transfers together repair the
    # two deficit rows and keep the bounded second coordinate unchanged.
    start = [0, 0, 0, 0]
    B = [[1, 2, 0, -3], [0, -2, 1, 1]]
    F = np.array([[1,0,0,0], [0,0,1,0]], dtype=np.int64)
    q, info = repair_walk(start, B, F, [1,1], 1, deadline=time.monotonic()+1)
    assert q == (1, 0, 1, -2)
    assert sum(q) == 0
    assert info['initial_rank'] == (2,2)
    assert info['final_rank'] == (0,0)
