import numpy as np

from scripts.search_joint_transducer_benders import (
    decoded_table,
    emission_vectors,
)


def test_ordinary_radix_is_one_state_special_case():
    vectors = emission_vectors(4, (0, 0), (0, 1))
    weights = (1, 1, 3, 6)
    assert decoded_table(11, vectors, weights) == tuple(
        sum(((word >> bit) & 1) * weights[bit] for bit in range(4)) % 11
        for word in range(16)
    )


def test_state_dependent_emission_is_not_forced_additive():
    vectors = emission_vectors(4, (1, 0, 0, 1), (1, -1, -1, 1))
    table = decoded_table(11, vectors, (1, 2, 4, 8))
    inferred = tuple((table[1 << bit] - table[0]) % 11 for bit in range(4))
    additive = tuple(
        sum(((word >> bit) & 1) * inferred[bit] for bit in range(4)) % 11
        for word in range(16)
    )
    assert table != additive


def test_emission_vector_shape():
    vectors = emission_vectors(5, (1, 0, 0, 1), (1, -1, -1, 1))
    assert np.asarray(vectors).shape == (32, 5)


def test_terminal_state_emission_is_an_extra_parameter():
    vectors = emission_vectors(
        4, (1, 0, 0, 1), (1, -1, -1, 1), (1, -1)
    )
    assert np.asarray(vectors).shape == (16, 5)
    table = decoded_table(11, vectors, (1, 2, 4, 8, 5))
    assert len(set(table)) == 11


def test_discovered_punctured_affine_pair_has_closed_form():
    width = 5
    powers = tuple(1 << bit for bit in range(width + 1))
    left = decoded_table(
        23,
        emission_vectors(
            width, (0, 1, 1, 1), (0, -1, -2, 1), (0, 1)
        ),
        powers,
    )
    right = decoded_table(
        23,
        emission_vectors(
            width, (1, 1, 1, 1), (-2, -1, -1, -2), (-2, 1)
        ),
        powers,
    )
    assert left == tuple(
        0 if word == 0 else (3 * word - (1 << width)) % 23
        for word in range(1 << width)
    )
    assert right == tuple(
        (2 * (word & 1) - word) % 23 for word in range(1 << width)
    )
