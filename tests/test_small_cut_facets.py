from itertools import product
import numpy as np
from compiler.small_cut_facets import cut_orbit,cut_to_quadratic,compatible_facet_indices
from scripts.polish_streaming_fixed_leaf import features


def test_triangle_orbit_maps_to_all_four_nonnegative_two_bit_cells():
    orbit=cut_orbit((-1,-1,1),0,3);assert len(orbit)==4
    Q=np.asarray([cut_to_quadratic(v[:-1],v[-1],3)for v in orbit]);_,F=features(range(4),2)
    energies=F@Q.T;assert np.min(energies)==0 and np.all(np.sum(energies>0,axis=0)==1)


def test_full_zero_pattern_mask_not_just_selected_minterms_is_required():
    Z=np.asarray([0b0011,0b0101,0b1111],dtype=np.uint64)
    assert compatible_facet_indices(Z,0b0001,2).tolist()==[0]
    assert compatible_facet_indices(Z,0b0011,2).tolist()==[0]
    assert compatible_facet_indices(Z,0b1011,2).tolist()==[]
