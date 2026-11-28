import numpy as np
from scripts.recover_positive_gap_alias_chart import rational_kernel_candidate
from scripts.polish_streaming_fixed_leaf import features


def test_rational_kernel_projection_preserves_every_required_zero_exactly():
    point=[0.,0.,0.,0.,1.+1e-12,0.,0.];zeros=[w for w in range(8) if not ((w&1) and (w&4))]
    q,proof=rational_kernel_candidate(point,zeros,3,16)
    _,Z=features(zeros,3)
    assert not np.any(Z.astype(np.int64)@np.asarray(q,dtype=np.int64))
    assert q==(0,0,0,0,1,0,0) and proof['free_coordinates']>0
