from itertools import product

import numpy as np
import pytest

from compiler.five_bit_tangent_module import Mod32Basis, add32, neg32, planes32
from scripts.probe_selected_mod32_orbit import local_controls, low_phase_coverage, replay


@pytest.mark.parametrize('a,b',list(product((False,True),repeat=2)))
def test_complete_mod32_orbit_local_cube_under_all_address_polarities(a,b):
    t,f,meta = local_controls(a,b)
    assert t.shape == f.shape == (8,32)
    assert meta['maxQ'] == 2 and meta['max_abs_h'] == 0
    assert meta['couplers'] == 16


@pytest.mark.parametrize('flags',list(product((False,True),repeat=3)))
def test_majority_reuse_orbit_is_globally_nonnegative_and_field_neutral(flags):
    b,c,w = flags
    t,f,meta = local_controls(b,c,reuse_majority=True,complement_majority=w)
    assert t.shape == f.shape == (8,32)
    assert meta['orbit_coordinates'] == 7 and meta['max_abs_h'] == 0
    if not any(flags):
        assert meta['maxQ'] == 4


def test_mod32_orbit_binds_actual_affine_inverse_decoders():
    m = 64
    l = np.arange(1,m,2,dtype=np.int64)
    r = np.array([pow(int(v),-1,m) for v in l],dtype=np.int64)
    b = np.column_stack((l>>1&1,1-(l>>2&1),l>>3&1))
    rec = replay(m,l,r,b)
    assert rec['unit_pairs'] == 1024
    assert rec['address_complements'] == dict(complement_b=True,complement_c=False)
    old_address = np.column_stack((b[:,0],1-b[:,1],b[:,2]))
    major = (old_address.sum(1)>=2).astype(np.int64)
    sharing = replay(m,l,r,np.column_stack((b,1-major)))
    assert sharing['unit_pairs'] == 1024 and sharing['orbit_coordinates'] == 7
    assert sharing['reused_majority_port'] == (3,True)


def test_projected_low_phase_census_is_complete_for_three_only():
    assert low_phase_coverage(3) == dict(low_coordinates=3,examined=165,arithmetic_covering_charts=[])
    assert len(low_phase_coverage(4)['arithmetic_covering_charts']) == 63


def test_z32_word_arithmetic_and_torsion():
    a = np.repeat(np.arange(32),32)
    b = np.tile(np.arange(32),32)
    assert add32(planes32(a),planes32(b)) == planes32((a+b)%32)
    assert neg32(planes32(b)) == planes32((-b)%32)
    b = Mod32Basis()
    b.insert(planes32(np.array([4,0])))
    b.insert(planes32(np.array([5,2])))
    assert b.solve(planes32(np.array([12,8])))[1] is not None
    assert b.solve(planes32(np.array([0,3])))[1] is None
