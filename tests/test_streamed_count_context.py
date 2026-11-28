import copy
import numpy as np
import pytest
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.integer_count_range import prepare as legacy_prepare, verify
from compiler.one_new_count_geometry import geometry, _geometry
from compiler.streamed_count_context import (PROFILE, prepare_leaf, summarize,
    StreamedCountRangeOracle, _validate_problem)
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle


def leaf8():
    return dict(modulus=8, target=1, variables=2, auxiliary_bits=0, coefficients=[0]*4,
                left_offset=1, right_offset=1, left_weights=[2,4], right_weights=[2,4])


def test_fresh_streamed_context_agrees_with_legacy_exact_minor():
    c = prepare_leaf(leaf8())
    old = legacy_prepare(c['B'])
    assert c['profile'] == PROFILE and len(c['zeros']) == 4
    for k in ('A', 'C', 'numerator'):
        assert np.array_equal(c['problem'][k], old[k])
    assert c['problem']['denominator'] == old['denominator']
    assert pack(c['labels']) == c['carry']
    s = summarize(c, [[0,1,1]])
    assert s['full_care_integer_bank_replayed'] and s['chart_complement_closed']


def test_streamed_symbolic_range_replays_original_integer_rows():
    c = prepare_leaf(leaf8())
    with StreamedCountRangeOracle(c['problem']) as oracle:
        r = oracle.solve((1,1), seconds=2)
    assert r['form'] is not None and verify(c['problem'], (1,1), r['form'])


def test_streamed_geometry_is_identical_to_legacy_on_small_control():
    c = prepare_leaf(leaf8())
    kwargs = dict(retained=0, new_outputs=1, native_equations=True, at_most=True)
    a = geometry(c['B'], c['carry'], [[0,1,1]], **kwargs)
    b = _geometry(c['B'], c['carry'], [[0,1,1]], **kwargs, maximum_rows=16384, maximum_inputs=48)
    assert a['cnf'].clauses == b['cnf'].clauses
    assert a['native_xor_equations'] == b['native_xor_equations']


def test_streamed_entry_does_not_relax_legacy_care_guards():
    c = prepare_leaf(leaf8())
    p = copy.deepcopy(c['problem'])
    p['A'] = np.tile(p['A'], (4096,1))
    p['C'] = np.tile(p['C'], (4096,1))
    with pytest.raises(ValueError, match='bounded'):
        legacy_prepare(p['A'][:,1:])
    with pytest.raises(ValueError, match='bounded'):
        SymbolicCountRangeOracle(p)
    with pytest.raises(ValueError, match='bounded'):
        geometry(p['A'][:,1:], 0, [[0,1,1]], 0, at_most=True)
    with StreamedCountRangeOracle(p) as oracle:
        r = oracle.solve((1,1), seconds=2)
    assert verify(p, (1,1), r['form'])


@pytest.mark.parametrize('field', ['C', 'numerator', 'denominator', 'profile'])
def test_changed_exact_minor_or_context_fails_closed(field):
    p = copy.deepcopy(prepare_leaf(leaf8())['problem'])
    if field == 'profile':
        p[field] = 'unreviewed'
    elif field == 'denominator':
        p[field] = 2
    else:
        p[field].flat[0] += 1
    with pytest.raises(ValueError, match='streamed'):
        _validate_problem(p)


def test_changed_polynomial_cannot_supply_a_trusted_zero_chart():
    leaf = leaf8()
    leaf['coefficients'][0] = 1
    with pytest.raises(ValueError):
        certified_chart(leaf)


def test_non_boolean_or_noninteger_count_form_rejected():
    c = prepare_leaf(leaf8())
    with pytest.raises(ValueError, match='integer'):
        summarize(c, [[0,1,.5]])
    with pytest.raises(ValueError, match='range'):
        summarize(c, [[0,3,3]])


def test_dyadic_denominator_two_matches_exhaustive_minor_labels():
    from itertools import product
    from compiler.integer_count_range import _prepare_affine
    # The four selected rows form a literal determinant-two Boolean minor.
    B = np.asarray([[0,0,0], [1,1,0], [1,0,1], [0,1,1], [1,1,1]], dtype=np.int64)
    p = _prepare_affine(np.column_stack((np.ones(len(B), dtype=np.int64), B)))
    assert p['denominator'] == 2
    p['profile'] = PROFILE
    feasible = set()
    for values in product(range(4), repeat=4):
        f = p['numerator']@np.asarray(values, dtype=np.int64)
        if np.any(f%2):
            continue
        f //= 2
        S = p['A']@f
        if not f[0]%2 and np.all((S >= 0) & (S <= 3)):
            feasible.add(tuple(int(v)%2 for v in f[1:]))
    with pytest.raises(ValueError, match='unimodular'):
        SymbolicCountRangeOracle(p)
    with StreamedCountRangeOracle(p) as oracle:
        for parity in product((0,1), repeat=3):
            r = oracle.solve(parity, seconds=2)
            assert (r['form'] is not None) == (parity in feasible)
            if r['form'] is not None:
                assert verify(p, parity, r['form'])


def test_denominator_two_divisibility_is_enforced_before_care_rows():
    from compiler.integer_count_range import _prepare_affine
    from pysat.solvers import Solver
    B = np.asarray([[0,0,0], [1,1,0], [1,0,1], [0,1,1]], dtype=np.int64)
    p = _prepare_affine(np.column_stack((np.ones(len(B), dtype=np.int64), B)))
    p['profile'] = PROFILE
    with StreamedCountRangeOracle(p) as oracle:
        # Only the 110-row has value one: inverse coefficients are halves.
        assumptions = [(-x if i != 1 else x) for i,x in enumerate(oracle.low)]
        assumptions += [-x for x in oracle.high]
        with Solver(name='m22', bootstrap_with=oracle.cnf.clauses) as engine:
            assert engine.solve(assumptions=assumptions) is False


def test_explicit_eight_output_profile_keeps_legacy_output_guard():
    from pysat.solvers import Solver
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)],dtype=np.int64)
    labels = B.sum(axis=1)//2
    masks = (1,2,3,4,5,6)
    old = [[0,1,1,1]]
    with pytest.raises(ValueError,match='bounded'):
        geometry(B,pack(labels),old,0,at_most=True,new_outputs=6)
    g = _geometry(B,pack(labels),old,0,new_outputs=6,at_most=True,
        maximum_rows=16384,maximum_inputs=48)
    assumptions = [(out*3+i+1)*(1 if mask >> i & 1 else -1)
                   for out,mask in enumerate(masks) for i in range(3)]
    with Solver(name='m22',bootstrap_with=g['cnf'].clauses) as engine:
        assert engine.solve(assumptions=assumptions)


@pytest.mark.parametrize('denominator',[4,8,16])
def test_larger_dyadic_moduli_keep_exact_integer_and_parity_semantics(denominator):
    # An intentionally unreduced rational inverse is still the SAME exact
    # map; this tests high modular bits independently of a particular chart.
    p = copy.deepcopy(prepare_leaf(leaf8())['problem'])
    p['denominator'] *= denominator
    p['numerator'] *= denominator
    p['C'] *= denominator
    with StreamedCountRangeOracle(p) as oracle:
        for parity in ((0,0),(1,0),(0,1),(1,1)):
            r = oracle.solve(parity,seconds=2)
            assert r['form'] is not None and verify(p,parity,r['form'])
