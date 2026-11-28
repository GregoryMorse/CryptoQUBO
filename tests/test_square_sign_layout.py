from itertools import product
from scripts.rechart_square_auxiliary_signs import legacy_to_flat,gauge
from scripts.search_alternating_full_modular_qubo import flat_to_modular_coefficients
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.modular_qubo import qubo_energy
import numpy as np


def test_auxiliary_legacy_layout_is_not_all_linear_then_pairs():
    original=3;auxiliary=2;n=5;flat=tuple(range(-8,8));legacy=flat_to_modular_coefficients(flat,original,auxiliary)
    assert legacy!=flat and legacy_to_flat(legacy,original,auxiliary)==flat
    for bits in product((0,1),repeat=n):
        word=sum(v<<i for i,v in enumerate(bits));F=features(np.asarray([word],dtype=np.uint64),n)[1]
        assert (F.astype(np.int64)@np.asarray(flat)).item()==qubo_energy(legacy,bits[:original],bits[original:])


def test_literal_gauge_identity_is_exact():
    q=tuple(range(-8,8));flip=[1,0,1,0,1];g=gauge(q,flip)
    for word in range(32):
        F=features(np.asarray([word],dtype=np.uint64),5)[1];old=word^sum(v<<i for i,v in enumerate(flip));O=features(np.asarray([old],dtype=np.uint64),5)[1]
        assert (F.astype(np.int64)@np.asarray(g)).item()==(O.astype(np.int64)@np.asarray(q)).item()
