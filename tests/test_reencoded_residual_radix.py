import numpy as np
import pytest
from scripts.search_reencoded_residual_radix import residual_geometry,portfolio,exact_small_candidate
from scripts.search_routed_copy_inverse_leaf import geometry,one_witness_per_prefix


@pytest.mark.parametrize('modulus,k,g,size',[(1024,6,11,64),(2048,7,13,128)])
def test_all_representations_cover_every_controller_prefix(modulus,k,g,size):
    old=geometry(modulus)
    for digits in portfolio(modulus//64):
        case,F,bounds,groups=residual_geometry(old,digits)
        assert case['controller_variables']==k and case['width']==g
        assert len(groups)==size and all(groups)
        pool=[w for group in groups for w in group]
        assert not np.any(bounds[pool])
        assert all(all(w&((1<<k)-1)==i for w in group) for i,group in enumerate(groups))
        assert not exact_small_candidate(F,bounds,groups,[0]*F.shape[1])
    with pytest.raises(ValueError):residual_geometry(old,(0,))
    with pytest.raises(ValueError):residual_geometry(old,(.5,))


def test_redundant_true_zeros_do_not_become_mandatory_equalities():
    assert one_witness_per_prefix([7,3,4],[1,1,3],4)==(3,4)
    with pytest.raises(ValueError):one_witness_per_prefix([7],[1],4)
    with pytest.raises(ValueError):one_witness_per_prefix([7,4],[1,2],4)
    with pytest.raises(ValueError):one_witness_per_prefix([7.5,4],[1,3],4)
