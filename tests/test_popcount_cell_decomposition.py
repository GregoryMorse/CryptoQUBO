from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from scripts.probe_popcount_cell_decomposition import cell_coefficients,enumerate_cells,exact_weights,greedy_relation_cover
from scripts.polish_cached_modular_leaf import lifted_qubo_features


@pytest.mark.parametrize('size',[2,3,5])
def test_all_literal_cells_match_their_nonnegative_popcount_formula(size):
    bits = np.asarray(list(product((0,1),repeat=size)),dtype=np.int8)
    features = lifted_qubo_features(bits,size)
    for flips in product((0,1),repeat=size):
        count = (bits*(1-2*np.asarray(flips))+np.asarray(flips)).sum(axis=1)
        expected = (count-1)**2 if size == 2 else (count-size//2)*(count-size//2-1)//2
        actual = features @ np.asarray(cell_coefficients(size,tuple(range(size)),flips))
        assert np.array_equal(actual,expected)
        assert actual.min() == 0


def test_cell_enumeration_preserves_every_chart_zero():
    bits = np.asarray(list(product((0,1),repeat=3)),dtype=np.int8)
    zeros = np.flatnonzero(bits.sum(axis=1) == 1)
    cells = enumerate_cells(bits,zeros)
    assert cells
    matrix = lifted_qubo_features(bits,3)
    assert all(np.all((matrix @ np.asarray(c['coefficients']))[zeros] == 0) for c in cells)


def test_rational_reconstruction_is_exact_and_nonnegative():
    assert exact_weights(np.asarray([[2,0],[0,3]]),(1,1),(.5,1/3)) == [Fraction(1,2),Fraction(1,3)]
    assert exact_weights(np.asarray([[1]]),(1,),(-1,)) is None
    assert exact_weights(np.asarray([[1]]),(2,),(.5,)) is None


def test_greedy_integer_cover_recovers_exactly_the_relation_not_just_valid_zeros():
    bits = np.asarray(list(product((0,1),repeat=3)),dtype=np.int8)
    features = lifted_qubo_features(bits,3).astype(np.int8)
    q = cell_coefficients(3,(0,1,2),(0,0,0))
    energy = features @ np.asarray(q)
    cells = enumerate_cells(bits,np.flatnonzero(energy == 0))
    cover = greedy_relation_cover(features,cells,energy)
    assert cover['active_cells'] == 1 and cover['minimum_nonzero_energy'] == 1
    assert np.array_equal(features @ np.asarray(cover['coefficients']),energy)
