from itertools import product

import numpy as np

from compiler.current_care_technology import pack
from scripts.audit_dyadic_frozen_orbit_sections import degree_profile,large_tangent_columns


def test_exact_degree_filtration_detects_quartic_on_a_native_cube():
    bits = np.array(list(product((0,1),repeat=4)),dtype=np.int64)
    target = pack(bits.prod(axis=1))
    report = degree_profile(tuple(map(pack,bits.T)),[],target,len(bits))
    assert [r['polynomial_rank'] for r in report] == [1,5,11,15,16]
    assert [r['member'] for r in report] == [False]*4+[True]
    assert report[-2]['dual_rows'] == list(range(16))


def test_relaxed_half_scale_tangent_columns_replay_at_mod32():
    m = 4096
    x = np.array([1,17,33,49,65,81,97,113],dtype=np.int64)
    y = np.array([pow(int(v),-1,16*m) for v in x],dtype=np.int64)
    inv32 = np.array([pow(int(v),-1,32) for v in x],dtype=np.int64)
    digits = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    affine = np.c_[np.ones(len(x),dtype=np.int64),digits]
    result = large_tangent_columns(m,256,affine,x,y,inv32)
    assert len(result) == 8 and all(len(col)==5 for col in result)
    assert any(any(v for v in col) for col in result)
