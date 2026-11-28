import numpy as np
from scripts.search_affine_square_witness_lp import square_case,exact_ray_conflict


def test_affine_square_groups_cover_semantics_not_every_minterm():
    F,valid,groups=square_case(5,[1,2,3],[1,4],0,0)
    assert len(groups)==5 and len(F)==32 and all(len(g)for g in groups)
    assert sum(map(len,groups))==valid.sum()


def test_farkas_block_requires_exact_cancellation():
    # q>=1 and -q>=0. A selected zero is impossible.
    F=np.asarray([[1]],dtype=np.int64);rhs=np.asarray([1]);selected=[0]
    proof=exact_ray_conflict(F,rhs,selected,np.asarray([-1.]),np.asarray([-1.]))
    assert proof and proof['zero_words']==[0]and proof['exact_rhs']==-1
    assert exact_ray_conflict(F,rhs,selected,np.asarray([-1.]),np.asarray([-.91]))is None
