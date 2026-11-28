from itertools import product
import numpy as np
import pytest
from compiler.count_mask_orbit import orthogonal_mask_orbit, signed_count_compositions


@pytest.mark.parametrize('k,frames,mask_count', [(4, 2, 8), (5, 6, 15), (6, 32, 32)])
def test_even_transvection_orbits_preserve_full_Gram_and_charge_every_state(k, frames, mask_count):
    r = orthogonal_mask_orbit([1 << i for i in range(k)])
    assert len(r['frames']) == frames
    # At odd k the all-ones characteristic vector is fixed and cannot be
    # the image of a distinct unit vector; for k=5 it is the missing mask.
    assert len(r['masks']) == mask_count
    assert all(len(f) == k for f in r['frames'])


def test_independent_count_extrema_forbid_nontrivial_signed_sum_composition():
    # Every extreme point of the quaternary range box is present. A linear
    # signed sum cannot stay in range3 unless at most one coefficient remains.
    B = np.asarray(list(product((0, 1), repeat=4)), dtype=np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    forms = [[0]+[3*int(i == j) for j in range(4)] for i in range(4)]
    r = signed_count_compositions(A, forms)
    assert r['records'] == []


def test_promised_count_correlations_construct_a_new_exact_integer_cell_without_solver():
    B = np.asarray([b for b in product((0, 1), repeat=3) if 0 < sum(b) < 3], dtype=np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    forms = [[0]+[3*int(i == j) for j in range(3)] for i in range(3)]
    r = signed_count_compositions(A, forms)
    assert [-3, 3, 3, 3] in [x['form'] for x in r['records']]
    assert all(np.all((A@x['form'] >= 0) & (A@x['form'] <= 3)) for x in r['records'])
