from itertools import product
import numpy as np
from sympy import Matrix
from compiler.band_variance_geometry import positive_definite_certificate,prepare,exclusion


def test_fraction_free_certificate_matches_exact_leading_minors():
    M=np.asarray([[5,2,1],[2,4,1],[1,1,3]],dtype=np.int64)
    proof=positive_definite_certificate(M)
    assert proof['positive_leading_principal_minors']==[int(Matrix(M[:i,:i].tolist()).det()) for i in (1,2,3)]
    assert positive_definite_certificate(np.asarray([[1,2],[2,1]],dtype=np.int64)) is None
    assert positive_definite_certificate(np.asarray([[1,1],[1,1]],dtype=np.int64)) is None


def test_a_real_seven_input_band_is_not_excluded_and_whitened_direction_is_useful():
    B=np.asarray(list(product((0,1),repeat=7)),dtype=np.int64);S=B.sum(axis=1)
    H=((S>=2)&(S<=5)).astype(np.int64);p=prepare(B,H)
    assert exclusion(p,4) is None
    first=p['directions'][0]
    assert first['variance_ratio']>=25/9
    prediction=p['Z']@np.asarray(first['theta'])
    outer=np.flatnonzero(H==0);sign=(prediction>0).astype(np.int64)
    correct=(S>=4).astype(np.int64)
    assert np.array_equal(sign[outer],correct[outer]) or np.array_equal(1-sign[outer],correct[outer])


def test_parity3_is_exactly_excluded_for_every_tested_weight_and_both_output_phases():
    B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);H=B.sum(axis=1)&1;p=prepare(B,H)
    for q in (4,6,8,16):
        for phase in (0,1):
            proof=exclusion(p,q,output_phase=phase)
            assert proof['exact_variance_ratio_obstruction']
            assert all(v>0 for v in proof['positive_definite_certificate']['positive_leading_principal_minors'])
