import numpy as np
import pytest
from scripts.polish_streamed_shared_trace import folded_problem,core_rows,separate_core
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_trace_relation_window import copied_norm_map
from sat_qubo.shared_inverse_leaf import metrics,verify_shared_leaf


@pytest.mark.parametrize('modulus',[1024,2048,4096])
def test_streamed_fold_keeps_exact_common_xor_polynomial_and_all_unit_pairs(modulus):
    p,selected,source=folded_problem(modulus);g=len(p['masks'])
    _,F,bounds=core_rows(p,selected)
    assert not np.any(bounds) and not np.any(F.astype(np.int64)@np.asarray(p['coefficients']))
    bad,audit=separate_core(p,p['coefficients'],exact=True)
    assert not bad and audit['assignments']==1<<g and not audit['complete_feature_matrix_allocated']
    leaf=compile_leaf(p)
    assert verify_sector_witnesses(p,leaf)['unit_pairs']==modulus//2
    assert verify_shared_leaf(leaf)['unit_pairs']==modulus//2
    assert metrics(leaf)['maxQ']==metrics(source)['maxQ']


def test_streamed_oracle_rejects_zero_polynomial_and_norm_map_handles19_coordinates():
    p,_,_=folded_problem(1024);g=len(p['masks'])
    bad,audit=separate_core(p,(0,)*(g*(g+1)//2+1),exact=True,chunk=127,batch=3)
    assert len(bad)==3 and audit['status']=='violated'
    T,shift=copied_norm_map(19,7,0)
    assert T.shape[1]==191 and len(shift)==len(T)
    with pytest.raises(ValueError):copied_norm_map(20,7,0)
