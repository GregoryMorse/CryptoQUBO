from itertools import product
import numpy as np
from compiler.affine_interval_projection import prepare,search
from compiler.integer_count_range import prepare as integer_prepare
from compiler.fixed_branch_gray_band import fit


def test_continuous_projection_seed_requires_and_passes_integer_replay():
    B=np.asarray(list(product((0,1),repeat=7)),dtype=np.int64);S=B.sum(axis=1)
    H=((S>=2)&(S<=5)).astype(np.int64);rng=np.random.default_rng(2244)
    seed=S+.2+B@rng.normal(0,.15,B.shape[1])
    result=search(prepare(B),H,seed,seconds=1)
    integer=fit(integer_prepare(B),H,result['branches'])
    assert integer['form'] is not None
    assert result['status']=='continuous_interval_seed_NOT_integer_feasibility'
    assert integer['complete_care_integer_range_and_Gray_labels_verified']


def test_gapped_count_projection_does_not_drop_a_physical_output():
    B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);S=B[:,0]+2*B[:,1]+8*B[:,2];H=B[:,1]^B[:,2]
    result=search(prepare(B),H,S.astype(float),large_weight=8)
    assert result['continuous_fit_found']
    integer=fit(integer_prepare(B),H,result['branches'],large_weight=8)
    assert integer['physical_output_cost']==2
