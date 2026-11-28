from copy import deepcopy
import pytest
from compiler.native_zero_chart_obstruction import verify


def fixture():
    # 1+2*popcount is 1 mod4 exactly on the even-parity vertices.
    decoder=dict(modulus=4,left_offset=1,right_offset=1,
                 left_weights=[2,2,2],right_weights=[0,0,0],target=1)
    zeros=[0,3,5,6]
    proof=dict(inequality_word_weights=[[w,1]for w in[1,2,4,7]],
               zero_word_weights=[[w,-1]for w in zeros])
    return decoder,zeros,proof


def test_exact_affine_parity_obstruction_without_solver_or_rank_claims():
    d,z,p=fixture();r=verify(p,d,3,z)
    assert r['positive_rhs']==4 and r['all_quadratic_moments_cancel_exactly']


def test_tampering_and_omitting_affine_or_free_modes_is_rejected():
    d,z,p=fixture();bad=deepcopy(p);bad['inequality_word_weights'][0][1]=2
    with pytest.raises(ValueError,match='moment'):verify(bad,d,3,z)
    d['left_offset']=3
    with pytest.raises(ValueError,match='invalid'):verify(p,d,3,z)
    d,z,p=fixture();d['left_weights'].append(2);d['right_weights'].append(0)
    with pytest.raises(ValueError,match='free arithmetic'):verify(p,d,3,z)
