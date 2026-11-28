import shutil

import numpy as np
import pytest

from compiler.integer_count_range import prepare
from compiler.phased_affine_count import fit
from scripts.probe_exact_tangent_exchange import join
from scripts.probe_wider_hub_counts import ranges


def test_phased_count_recovers_majority_modulo_an_unknown_affine_phase():
    pytest.importorskip('pysat')
    B=np.asarray([[(w>>j)&1 for j in range(3)] for w in range(8)],dtype=np.int64)
    original=B.sum(axis=1)//2
    target=original^B[:,0]
    P=prepare(B)
    result=fit(P,target,seconds=3)
    assert result['status']=='exact_phased_affine_count'
    values=P['A']@np.asarray(result['form'],dtype=np.int64)
    assert np.all((0<=values)&(values<=3))
    assert np.array_equal(values//2,target^result['phase'])


@pytest.mark.skipif(shutil.which('g++') is None,reason='native research join requires g++')
def test_three_new_cells_join_exactly_across_multiple_machine_words():
    seed=tuple(range(6)); r=[1<<i for i in seed]
    a,b=1<<68,1<<79
    codes=r+[a^3,b^12,a^b^48]
    selected,detail=join(codes,seed,3,5)
    assert set(selected)=={6,7,8} and detail['status']=='native_exchange_match'
    chosen,detail=join(r+[a,b,a^b^64],seed,3,5)
    assert chosen==seed and detail['complete_target_scope_if_no_match']


def test_centered_hub_range_census_replays_both_holes():
    n=6
    words=[w for w in range(1<<n) if 0<(w&31)<31]
    columns=[(1<<len(words))-1,*[sum(((w>>i)&1)<<j for j,w in enumerate(words)) for i in range(n)]]
    certified,result=ranges(columns,0,4)
    assert result['complete_centered_hub_range_census']
    assert (0,1,2,3,4) in certified
    for cell,(mask,shift) in certified.items():
        assert shift==1 and 0 in cell
        for w in words:
            s=sum(((w>>i)&1)^((mask>>j)&1) for j,i in enumerate(cell))
            assert 1<=s<=len(cell)-1
