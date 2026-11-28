from itertools import product
import numpy as np
import pytest
from compiler.integer_count_range import prepare
from compiler.bridge_minor_range import band, solve, subset_cnf
from compiler.bridge_count_band import verify_centered_form


def cube(n):
    return np.asarray([[w >> j & 1 for j in range(n)] for w in range(1 << n)], dtype=np.int64)


@pytest.mark.parametrize('encoding', ['bdd', 'binary'])
@pytest.mark.parametrize('joint', [False, True])
def test_all_small_minor_words_match_the_mathematical_model(joint, encoding):
    from pysat.solvers import Solver
    B = cube(2)
    p = prepare(B)
    target = np.asarray([0, 1, 1, 0], dtype=np.int64)
    old = np.column_stack((target, target ^ B[:, 0], target ^ B[:, 1]))
    options = dict(old=old) if joint else dict(fixed_target=target)
    clauses, _ = subset_cnf(p, list(range(4)), encoding=encoding, **options)
    with Solver(name='m22', bootstrap_with=clauses) as solver:
        for minor in product(range(8), repeat=3):
            minor = np.asarray(minor, dtype=np.int64)
            S = p['C'] @ minor
            form = p['numerator'] @ minor
            t = old.sum(axis=1) % 2 if joint else target
            phase = p['numerator'] @ (t[p['minor_rows']] ^ band(minor)) % 2 if joint else np.zeros(3, dtype=np.int64)
            expected = (minor[0] <= 3 and np.all(minor <= 6) and 2*form[0]+sum(form[1:]) == 6
                        and np.all((0 <= S) & (S <= 6))
                        and not np.any(band(S) ^ t ^ (p['A'] @ phase % 2)))
            assumptions = [(3*j+bit+1)*(1 if int(value) >> bit & 1 else -1)
                           for j, value in enumerate(minor) for bit in range(3)]
            if joint:
                assumptions += [10, 11, 12]
            assert solver.solve(assumptions=assumptions) == bool(expected)


@pytest.mark.parametrize('encoding', ['bdd', 'binary'])
@pytest.mark.parametrize('joint', [False, True])
def test_six_input_bridge_recovers_an_exact_integer_form(joint, encoding):
    B = cube(6)
    target = band(B.sum(axis=1))
    p = prepare(B)
    options = dict(old=np.column_stack((target, target, target))) if joint else dict(fixed_target=target)
    r = solve(p, seconds=4, encoding=encoding, **options)
    assert r['form'] is not None, r['status']
    expected = target ^ (p['A'] @ np.asarray(r['phase']) % 2)
    assert verify_centered_form(B, expected, r['form'])
    assert not r['coefficient_cap_imposed']
    clauses, variables = subset_cnf(p, r['encoded_row_indices_in_order'], encoding=encoding, **options)
    assert variables == r['CNF_variables'] and len(clauses) == r['CNF_clauses']


def test_nonunimodular_and_non_boolean_models_are_rejected():
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        solve(prepare(B), fixed_target=[0, 0, 0, 1])
    with pytest.raises(ValueError, match='Boolean'):
        solve(prepare(cube(2)), fixed_target=[0, 1, 2, 0])
    with pytest.raises(ValueError, match='exactly one'):
        solve(prepare(cube(2)))


@pytest.mark.parametrize('encoding', ['bdd','binary'])
def test_fixed_low_coefficients_and_selectors_are_checked_not_confused_with_output_phase(encoding):
    B=cube(6)
    target=band(B.sum(axis=1))
    old=np.column_stack((target,target,target))
    p=prepare(B)
    parity=[0,1,1,1,1,1,1]
    options=dict(old=old,fixed_parity=parity,fixed_selected=[0,1,2],encoding=encoding)
    r=solve(p,seconds=5,**options)
    assert r['form']is not None,r['status']
    assert np.array_equal(np.asarray(r['form'])%2,parity)
    assert r['selected']==[0,1,2]
    expected=target^(p['A']@np.asarray(r['phase'])%2)
    assert verify_centered_form(B,expected,r['form'])
    clauses,variables=subset_cnf(p,r['encoded_row_indices_in_order'],**options)
    assert variables==r['CNF_variables']and len(clauses)==r['CNF_clauses']


def test_fixed_parities_reject_nonbinary_or_misaligned_labels():
    p=prepare(cube(2))
    with pytest.raises(ValueError,match='coefficient parities'):
        solve(p,fixed_target=[0,1,1,0],fixed_parity=[0,2,0])
    with pytest.raises(ValueError,match='fixed old selectors'):
        solve(p,fixed_target=[0,1,1,0],fixed_selected=[0,1,2])


@pytest.mark.parametrize('encoding',['bdd','binary'])
def test_every_tiny_minor_word_obeys_the_fixed_coefficient_parities(encoding):
    from pysat.solvers import Solver
    p=prepare(cube(2))
    target=np.asarray([0,1,1,0],dtype=np.int64)
    parity=[1,0,0]
    old=np.column_stack((target,target,target))
    clauses,_=subset_cnf(p,list(range(4)),old=old,encoding=encoding,fixed_parity=parity,fixed_selected=[0,1,2])
    with Solver(name='m22',bootstrap_with=clauses)as solver:
        for word in product(range(8),repeat=3):
            minor=np.asarray(word,dtype=np.int64)
            form=p['numerator']@minor
            values=p['C']@minor
            phase=p['numerator']@(target[p['minor_rows']]^band(minor))%2
            expected=(word[0]<=3 and max(word)<=6 and np.array_equal(form%2,parity)
                      and 2*form[0]+sum(form[1:])==6 and np.all((values>=0)&(values<=6))
                      and not np.any(band(values)^target^(p['A']@phase%2)))
            assumptions=[(3*j+bit+1)*(1 if value>>bit&1 else-1)for j,value in enumerate(word)for bit in range(3)]
            assert solver.solve(assumptions=assumptions)==bool(expected)
