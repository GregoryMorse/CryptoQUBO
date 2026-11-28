from itertools import product, combinations
import random
import numpy as np
from compiler.integer_count_range import prepare
from compiler.non_dyadic_count_packets import zero_codes
from compiler.weighted_count_wire_completion import two_readout_root_weights
from compiler.ternary_readout_geometry import (half_masks, binary_space, context, equations,
    geometry, lifted_word, witness, fit, add_integer_interval, consistency_cnf,
    model_fingerprint, replay_exclusion)


def test_signed_half_bit_identity_on_every_small_boolean_assignment():
    rng = random.Random(2146)
    for d in range(1, 8):
        pairs = list(combinations(range(d), 2))
        for _ in range(16):
            coefficients = [rng.randrange(-17, 18) for _ in range(d)]
            low, linear, quadratic = half_masks(coefficients)
            for word in range(1 << d):
                pair_word = sum(((word >> j & 1)*(word >> k & 1)) << i for i, (j, k) in enumerate(pairs))
                value = sum(c*(word >> j & 1) for j, c in enumerate(coefficients))
                assert value & 1 == (low & word).bit_count() & 1
                assert (value//2) & 1 == ((linear & word).bit_count() ^ (quadratic & pair_word).bit_count()) & 1


def test_lifted_binary_spaces_and_low_selector_projection_match_exhaustive_truth():
    rng = random.Random(2146)
    for n in range(3, 9):
        for _ in range(30):
            rows = [(rng.randrange(1 << n), rng.randrange(2)) for _ in range(rng.randrange(1, 14))]
            result = binary_space(rows, n, 3)
            actual = {w for w in range(1 << n) if all((m & w).bit_count() % 2 == r for m, r in rows)}
            if result['status'] != 'exact_GF2_affine_space':
                assert not any((w & 7).bit_count() >= 3 for w in actual)
            else:
                found = {result['particular']}
                for vector in result['nullspace']:
                    found |= {w ^ vector for w in tuple(found)}
                assert found == actual
                assert result['possible_old_subsets'] == sorted({w & 7 for w in actual})


def test_ternary_geometry_contains_exactly_the_required_parity_on_valid_heights():
    B = np.asarray([[w >> j & 1 for j in range(2)] for w in range(4)], dtype=np.int64)
    old = np.column_stack((B[:, 0]*B[:, 1], B[:, 0], B[:, 1]))
    ctx = context(prepare(B), old); p = ctx['problem']
    for U, weights in product((np.asarray([0, 2, 4, 6]), np.asarray([2, 3, 3, 4])), two_readout_root_weights()):
        rows, _sources, failure = equations(ctx, U, weights)
        for minor in product(range(3), repeat=ctx['d']):
            heights = p['C'] @ np.asarray(minor, dtype=np.int64)
            form = p['numerator'] @ np.asarray(minor, dtype=np.int64)
            if np.any((heights < 0) | (heights > 2)):
                continue
            for selected in range(8):
                word = lifted_word(ctx, minor, selected)
                encoded = failure is None and all((m & word).bit_count() % 2 == r for m, r in rows)
                codes = [zero_codes(int(u+t)+(sum(weights)-7)//2, weights) for u, t in zip(U, heights)]
                expected = (2*form[0]+sum(form[1:])) % 4 == 2 and all(codes)
                if expected:
                    output = np.asarray([c[0].bit_count() % 2 for c in codes], dtype=np.int64)
                    target = old @ np.asarray([selected >> j & 1 for j in range(3)]) % 2
                    phase = p['numerator'] @ (target[ctx['minor']] ^ output[ctx['minor']]) % 2
                    expected = not np.any(output ^ target ^ (p['A'] @ phase % 2))
                assert encoded == bool(expected)
                found = witness(ctx, U, weights, word)
                assert (found is not None) == bool(expected and selected == 7 and 2*form[0]+sum(form[1:]) == 2)


def test_a_ternary_affine_form_needs_no_boolean_decomposition_in_a_root():
    # P(T-2u-3v) is globally nonnegative for ANY integer-affine T.
    # T need not be Boolean or be enforced separately off the parent zeros.
    for x, y, u, v in product((0, 1), repeat=4):
        T = -2+5*x-3*y
        residual = T-2*u-3*v
        assert residual*(residual-1)//2 >= 0


def test_consistency_and_integer_height_fitter_recovers_known_three_old_state_control():
    B = np.asarray([[w >> j & 1 for j in range(3)] for w in range(8)], dtype=np.int64)
    x, y, z = B.T
    old = np.column_stack((x*y, x*z, y*z))
    ctx = context(prepare(B), old)
    # U=(1-x+y+z)+(2-x) is a sum of two centered0..3counts.
    # T=1 works. Its root parity is1 XOR MAJ(x,y,z) XOR x.
    U = 3-2*x+y+z
    result = geometry(ctx, U, (2, 3))
    assert result['status'] == 'exact_GF2_affine_space'
    expected = lifted_word(ctx, [1]*ctx['d'], 7)
    rows, _sources, _failure = equations(ctx, U, (2, 3))
    assert all((m & expected).bit_count() % 2 == r for m, r in rows)
    assert witness(ctx, U, (2, 3), expected) is not None
    found = fit(ctx, U, (2, 3), result, seconds=2)
    assert found['status'] == 'exact_full_care_affine_ternary_count_found'
    assert found['witness']['selected'] == [0, 1, 2]


def test_integer_interval_normalizes_signed_aliased_and_constant_literals():
    from compiler.weighted_range_cnf import WeightedRangeCNF
    from pysat.solvers import Solver
    cnf = WeightedRangeCNF(2)
    literals = [1, -1, 2, cnf.truth, -cnf.truth]
    coefficients = [3, -4, 7, 5, 9]
    add_integer_interval(cnf, literals, coefficients, 4, 9)
    with Solver(name='m22', bootstrap_with=cnf.clauses) as solver:
        for x, y in product((0, 1), repeat=2):
            expected = 4 <= 3*x-4*(1-x)+7*y+5 <= 9
            assert solver.solve(assumptions=[1 if x else -1, 2 if y else -2]) == expected


def test_product_meanings_reject_a_satisfiable_but_inconsistent_lifted_space():
    from pysat.solvers import Solver
    B = np.asarray([[w >> j & 1 for j in range(2)] for w in range(4)], dtype=np.int64)
    ctx = context(prepare(B), np.column_stack((B[:, 0]*B[:, 1], B[:, 0], B[:, 1])))
    rows = [(1 << j, 1) for j in range(3)]
    rows += [(1 << ctx['a_offset'], 1), (1 << (ctx['a_offset']+1), 1),
             (1 << ctx['pair_offset'], 0)]
    relaxed = binary_space(rows, ctx['lifted_variables'], ctx['k'])
    assert relaxed['status'] == 'exact_GF2_affine_space'
    cnf, _literals = consistency_cnf(ctx, relaxed)
    with Solver(name='m22', bootstrap_with=cnf.clauses) as solver:
        assert not solver.solve()
    U = np.asarray([0, 2, 4, 6])
    assert model_fingerprint(ctx, U, (2, 3)) != model_fingerprint(ctx, U+1, (2, 3))
    import pytest
    with pytest.raises(ValueError, match='source-bound'):
        replay_exclusion(ctx, U, (2, 3), dict(status='exact_ternary_consistency_excluded',
            model_fingerprint='wrong', proof_lines=['0']))
