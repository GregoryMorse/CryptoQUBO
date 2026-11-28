import numpy as np
from scripts.profile_zero_chart_release_matroid import minimal_releases


def test_left_kernel_circuits_exactly_locate_single_pair_and_triple_releases():
    # The first three rows form one dependency;row3is an essential direction.
    Z=np.asarray([[1,0,0],[0,1,0],[1,1,0],[0,0,1]])
    p=minimal_releases(Z)
    assert p['singleton_releases']==[(3,)]
    assert p['pair_releases']==[(0,1),(0,2),(1,2)] and not p['triple_releases']
    # Uniform rank2teacher on four rows:delete any three to lose rank.
    Z=np.asarray([[1,0],[0,1],[1,1],[1,2]])
    p=minimal_releases(Z)
    assert not p['singleton_releases'] and not p['pair_releases']
    assert len(p['triple_releases'])==4 and p['minimum_release_size']==3
