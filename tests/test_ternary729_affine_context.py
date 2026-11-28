import itertools

import numpy as np

from scripts.census_ternary729_affine_context import context_model, solve_mod3


def test_mod3_inconsistent_and_free_systems_are_exact():
    assert solve_mod3([[1], [1]], [0, 1]) is None
    solution, kernel = solve_mod3([[1, 2, 0], [2, 1, 0]], [1, 2])
    assert np.array_equal(np.asarray([[1, 2, 0], [2, 1, 0]]) @ solution % 3, [1, 2])
    assert len(kernel) == 2
    assert all(not np.any(np.asarray([[1, 2, 0], [2, 1, 0]]) @ v % 3) for v in kernel)


def test_linear_context_needs_no_read_ports():
    inputs = np.asarray(list(itertools.product((0, 1), repeat=3)))
    target = (1 + inputs @ [2, 1, 2]) % 3
    model = context_model(inputs, target, ())
    assert model is not None and model['exact_rows_verified'] == 8
    assert model['observed_context_words'] == 1


def test_product_context_is_localized_after_removing_affine_term():
    inputs = np.asarray(list(itertools.product((0, 1), repeat=3)))
    target = (inputs[:, 0] * inputs[:, 1] + inputs[:, 2]) % 3
    assert context_model(inputs, target, ()) is None
    assert all(context_model(inputs, target, (i,)) is None for i in range(3))
    model = context_model(inputs, target, (0, 1))
    assert model is not None
    assert model['affine_labels'][3] == 1
    assert model['context_values'] == [0, 0, 0, 1]


def test_missing_context_words_are_not_fabricated():
    model = context_model([[0, 0], [1, 1]], [0, 2], (0, 1))
    assert model is not None
    assert model['context_values'][1:3] == [-1, -1]
