from itertools import product
import numpy as np
from scripts.synthesize_full_teacher_root_cover import verify_cover_root,verify_no_cover


def test_three_partial_adjacent_roots_collectively_enforce_majority():
    A=np.asarray([[1,*b,int(sum(b)>=2)]for b in product((0,1),repeat=3)],dtype=np.int64)
    covered=set()
    for a in([0,1,1,0,-1],[0,1,0,1,-1],[0,0,1,1,-1]):
        rows=verify_cover_root(A,a,4);assert len(rows)<8;covered.update(rows)
    assert covered==set(range(8))


def test_no_cover_bound_uses_all_original_affine_coefficients():
    # With both output labels at identical prefix, t=1-y is the only root.
    A=np.asarray([[1,0,0],[1,0,1]],dtype=np.int64)
    cert=dict(scale=1,lower_weights=[(1,-1)],upper_weights=[(0,1)],output_equality_weight=2,coverage_upper_numerator=0)
    assert verify_no_cover(A,2,[0,1],cert)['upper_numerator']==0
