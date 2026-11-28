from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.gray_count_range import gray, solve, subset_cnf, allowed_values, count_output
from scripts.certify_affine_root_enumeration import RangeBDD


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_every_scalar_count_has_unique_two_binary_digits_and_middle_band():
    for S in range(8):
        zeros = [(u, v) for u, v in product((0, 1), repeat=2)
                 if (S-2*u-4*v)*(S-2*u-4*v-1)//2 == 0]
        assert zeros == [((S//2) & 1, (S//4) & 1)]
        assert zeros[0][0] ^ zeros[0][1] == int(2 <= S <= 5)


@pytest.mark.parametrize('arity', [2, 3, 4])
def test_full_cube_AND_can_be_recovered_with_a_joint_affine_phase(arity):
    B = cube(arity)
    p = prepare(B)
    target = np.prod(B, axis=1)
    r = solve(p, target, seconds=5)
    assert r['form'] is not None, r['status']
    values = p['A']@np.asarray(r['form'])
    assert set(values) <= set(range(8))
    assert not np.any(gray(values) ^ (p['A']@np.asarray(r['phase']) % 2) ^ target)
    assert not r['coefficient_cap_imposed']


def test_saved_subset_constraints_accept_the_exact_returned_witness():
    from pysat.solvers import Solver
    B = cube(3)
    p = prepare(B)
    target = np.prod(B, axis=1)
    r = solve(p, target, seconds=5)
    clauses, variables = subset_cnf(p, target, r['encoded_row_indices_in_order'])
    assert variables == r['CNF_variables'] and len(clauses) == r['CNF_clauses']
    minor = p['A'][p['minor_rows']]@np.asarray(r['form'])
    assumptions = [(3*j+bit+1)*(1 if value >> bit & 1 else -1)
                   for j, value in enumerate(map(int, minor)) for bit in range(3)]
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        assert solver.solve(assumptions=assumptions)


def test_nonunimodular_or_nonBoolean_target_is_not_silently_accepted():
    p = prepare(cube(2))
    with pytest.raises(ValueError, match='Boolean'):
        solve(p, [0, 0, 0, 2])
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        solve(prepare(B), [0, 0, 0, 1])


def test_subset_CNF_exactly_matches_all_small_minor_words_not_just_one_witness():
    from pysat.solvers import Solver
    B = cube(2)
    p = prepare(B)
    target = np.prod(B, axis=1)
    clauses, _ = subset_cnf(p, target, list(range(len(B))))
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        for values in product(range(8), repeat=3):
            word = np.asarray(values, dtype=np.int64)
            S = p['C']@word
            phase = p['numerator']@(target[p['minor_rows']] ^ gray(word)) % 2
            expected = (values[0] <= 3 and np.all((0 <= S) & (S <= 7))
                        and not np.any(gray(S) ^ (p['A']@phase % 2) ^ target))
            assumptions = [(3*j+bit+1)*(1 if value >> bit & 1 else -1)
                           for j, value in enumerate(values) for bit in range(3)]
            assert solver.solve(assumptions=assumptions) == bool(expected)
    assert np.array_equal(gray(np.arange(8)), gray(7-np.arange(8)))


@pytest.mark.parametrize('gap', [2, 3, 4, 8])
def test_gapped_single_output_CNF_matches_every_small_minor_word(gap):
    from pysat.solvers import Solver
    p = prepare(cube(2))
    target = np.asarray([0, 0, 0, 1], dtype=np.int64)
    clauses, _ = subset_cnf(p, target, list(range(4)), output_gap=gap)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        for bits in product((0, 1), repeat=6):
            minor = np.asarray([bits[2*j]+gap*bits[2*j+1] for j in range(3)], dtype=np.int64)
            S = p['C']@minor
            phase = p['numerator']@(target[p['minor_rows']] ^ count_output(minor, gap)) % 2
            expected = (not bits[1] and np.all(allowed_values(S, gap))
                        and not np.any(count_output(S, gap) ^ (p['A']@phase % 2) ^ target))
            assumptions = [(j+1)*(1 if bit else -1) for j, bit in enumerate(bits)]
            assert solver.solve(assumptions=assumptions) == bool(expected)


def test_a_promised_gapped_relation_is_recovered_without_fixing_its_phase():
    # Nonlinear promised target:the basis vertices plus1111. S=sum(x)
    # has values0,1,4;P(S-4z) is a valid complete graph on this care.
    B = cube(4)
    B = B[(B.sum(axis=1) <= 1) | (B.sum(axis=1) == 4)]
    p = prepare(B)
    target = (B.sum(axis=1) == 4).astype(np.int64) ^ B[:, 0]
    r = solve(p, target, seconds=3, output_gap=4)
    assert r['form'] is not None and r['physical_outputs'] == 1
    S = p['A']@np.asarray(r['form'])
    assert np.all(allowed_values(S, 4))
    assert not np.any(count_output(S, 4) ^ (p['A']@np.asarray(r['phase']) % 2) ^ target)
