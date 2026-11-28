import numpy as np

from scripts.recover_exact_moment_support import recover_from_support
from scripts.search_ternary_context_product_cell import verify_conditional_farkas


def test_fraction_free_recovery_handles_weights_beyond_rounding_guard():
    huge=10**15+37
    matrix=np.asarray(((1,0),(1,huge),(1,1)),dtype=np.int64)
    thresholds=np.asarray((1,0,0),dtype=np.int64)
    proof,diagnostic=recover_from_support(np.asarray((-(huge-1),-1,0),dtype=float),
        np.asarray((huge,),dtype=float),matrix,thresholds,[2])
    assert proof and verify_conditional_farkas(proof,matrix,thresholds,[2])
    assert max(abs(v) for _,v in proof['zero_weights'])>10**12
    assert diagnostic['status']=='verified'


def test_incorrect_ray_support_cannot_prune_a_master():
    matrix=np.eye(2,dtype=np.int64)
    proof,diagnostic=recover_from_support(np.asarray((-1,0)),np.asarray((1,)),matrix,np.asarray((1,0)),[1])
    assert proof is None and diagnostic['status']=='unknown'
