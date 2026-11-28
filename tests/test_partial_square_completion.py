import itertools

from sat_qubo.modular_qubo import qubo_energy
from scripts.complete_partial_square_certificate import isolate_missing_words


def test_two_isolation_witnesses_complete_copy_relation_without_false_zeros():
    # Base Q=1 separates invalid copy words but has no valid zero.
    coefficients = isolate_missing_words((0,0,0,1), 2, [(0,1),(3,1)])
    for bits in itertools.product((0,1), repeat=2):
        energies = [qubo_energy(coefficients, bits, aux)
                    for aux in itertools.product((0,1), repeat=2)]
        assert min(energies) == (0 if bits[0] == bits[1] else 1)


def test_isolation_preserves_existing_zero_and_completes_a_positive_one():
    # Q=x: the word zero already has zero energy, word one is newly exposed.
    coefficients = isolate_missing_words((1,0), 1, [(1,1)])
    assert min(qubo_energy(coefficients, (0,), (a,)) for a in (0,1)) == 0
    assert min(qubo_energy(coefficients, (1,), (a,)) for a in (0,1)) == 0


def test_catalog_contains_compact_complete_mod29_square():
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.modular_qubo import ExistentialModularSquareProblem, verify_existential_modular_multiplication_qubo
    entry = load_modular_cache()[29, -1, True]
    auxiliary_bits = len(entry[7])
    assert len(entry[2]) + len(entry[4]) + auxiliary_bits <= 13
    assert auxiliary_bits <= 1
    assert max(map(abs, entry[6])) <= 38
    problem = ExistentialModularSquareProblem(29, tuple(entry[2]), tuple(entry[4]))
    verified, message, witnesses = verify_existential_modular_multiplication_qubo(
        problem, entry[6], auxiliary_bits, tolerance=0)
    assert verified, message
    assert len(witnesses) == 29


def test_catalog_contains_compact_complete_mod31_square():
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.modular_qubo import ExistentialModularSquareProblem, verify_existential_modular_multiplication_qubo
    entry = load_modular_cache()[31, -1, True]
    auxiliary_bits = len(entry[7])
    assert len(entry[2]) + len(entry[4]) + auxiliary_bits <= 15
    assert auxiliary_bits <= 2
    assert max(map(abs, entry[6])) <= 144
    problem = ExistentialModularSquareProblem(31, tuple(entry[2]), tuple(entry[4]))
    verified, message, witnesses = verify_existential_modular_multiplication_qubo(
        problem, entry[6], auxiliary_bits, tolerance=0)
    assert verified, message
    assert len(witnesses) == 31


def test_complete_point_keeps_a_complete_integer_seed_without_extra_variables():
    import numpy as np
    from scripts.complete_partial_square_certificate import complete_square_point
    from scripts.probe_compact_square_radices import square_table
    from tests.test_structured_square_seeds import seed
    source = seed()
    _bits, matrix, _margins, groups = square_table(13, source['left_basis'], source['right_basis'])
    energies = matrix @ np.asarray(source['coefficients'])
    point = {'continuous_coefficients': source['coefficients'],
             'selected_words': [int(group[np.argmin(energies[group])]) for group in groups],
             'fiber_minima': [int(energies[group].min()) for group in groups]}
    result = complete_square_point(13, source['left_basis'], source['right_basis'], point)
    assert result['auxiliary_bits'] == 0
    assert result['verification']['covered_semantics'] == 13
    assert result['verification']['minimum_invalid_energy'] >= 1


def test_completion_rejects_an_insufficient_auxiliary_budget():
    import pytest
    from scripts.complete_partial_square_certificate import complete_square_point
    from scripts.probe_compact_square_radices import square_table
    _bits, matrix, _margins, groups = square_table(5, (1,2,2), (1,4))
    coefficients = [0] * matrix.shape[1]
    coefficients[-1] = 1
    point = {'continuous_coefficients': coefficients,
             'selected_words': [int(group[0]) for group in groups], 'fiber_minima': [1]*5}
    with pytest.raises(ValueError, match='5 isolation witnesses'):
        complete_square_point(5, (1,2,2), (1,4), point, maximum_auxiliaries=1)
