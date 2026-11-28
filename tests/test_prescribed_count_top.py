from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.prescribed_count_top import fit, strict_separator


def cube(n):
    B = np.asarray(list(product((0, 1), repeat=n)), dtype=np.int64)
    return B, prepare(B)


def test_two_output_count_strictly_extends_one_output_slab():
    B, problem = cube(4); H = np.prod(B, axis=1)
    old = fit(problem, H, output_bits=1)
    assert old['form'] is None
    assert old['LP_status'] == 2
    new = fit(problem, H, output_bits=2)
    assert new['form'] == [0, 1, 1, 1, 1]
    assert new['physical_output_cost'] == 2
    # Independent full native cube:count sum,bit1=u,bit2=v.
    A = problem['A']; counts = A @ np.asarray(new['form'], dtype=np.int64)
    zeros = []
    for i, row in enumerate(B):
        for u, v in product((0, 1), repeat=2):
            residual = int(counts[i])-2*u-4*v
            energy = residual*(residual-1)//2
            assert energy >= 0
            if energy == 0:
                zeros.append((i, u, v))
                assert v == H[i]
                assert u == (counts[i] >> 1) & 1
    assert len(zeros) == len(B)


def test_higher_count_bit_and_separator_upper_bound_are_replayed():
    B, problem = cube(4); H = np.prod(B, axis=1)
    screen = strict_separator(problem, H)
    assert screen['separator_form'] is not None
    assert screen['all_integer_count_values_and_top_labels_verified']
    S = problem['A'] @ np.asarray(screen['count_form'], dtype=np.int64)
    assert np.array_equal(S//(1 << screen['output_bits']), H)
    wide = fit(problem, H, output_bits=3)
    assert wide['form'] is not None
    assert np.array_equal((problem['A'] @ np.asarray(wide['form']))//8, H)


def test_non_threshold_XOR_is_only_a_literal_label_screen():
    B, problem = cube(3); H = B[:, 0] ^ B[:, 1]
    screen = strict_separator(problem, H)
    assert screen['LP_status'] == 2
    assert screen['status'] == 'native_threshold_LP_screen_NOT_exact_exclusion'
    assert not screen['arbitrary_output_phase_searched']


def test_constant_or_non_boolean_labels_are_rejected():
    B, problem = cube(3)
    for H in (np.zeros(len(B), dtype=np.int64), np.full(len(B), 2, dtype=np.int64)):
        with pytest.raises(ValueError):
            fit(problem, H)
    with pytest.raises(ValueError):
        fit(problem, B[:, 0], output_bits=7)
