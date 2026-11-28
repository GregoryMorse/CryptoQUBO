import pytest
from scripts.search_inversion_orbit_rechart import inversion_orbits,orbit_decoder
from scripts.search_balanced_shared_rechart import rechart_domain
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_orbit_partition_is_complete_and_involutive():
    source=compile_shared_inverse_leaf(512);domain=rechart_domain(source,8)
    orbits,indices,fixed=inversion_orbits(domain['x'],domain['y'])
    assert len(fixed)==4 and len(orbits)==126
    assert sum(2 for _ in orbits)+len(fixed)==256
    assert all(indices[i]==indices[j]>=0 for i,j in orbits)
    with pytest.raises(ValueError):inversion_orbits([3,5,1],[1,3,5])


def test_keep_and_full_swap_preserve_exact_complete_control():
    source=compile_shared_inverse_leaf(512)
    for side in ('left','right'):
        values=(source[side+'_offset'],*source[side+'_weights'])
        leaf=orbit_decoder(source,tuple(values))
        assert leaf['auxiliary_bits']==0
        assert leaf['coefficients']==source['coefficients']
        assert verify_shared_leaf(leaf)['unit_pairs']==256


def test_every_orbit_mask_is_a_permutation_before_affine_labelability():
    modulus=64;y=list(range(1,modulus,2));x=[pow(v,-1,modulus) for v in y]
    orbits,indices,fixed=inversion_orbits(x,y)
    for mask in range(1<<len(orbits)):
        labels=[x[i] if indices[i]>=0 and mask>>int(indices[i])&1 else y[i] for i in range(len(y))]
        assert sorted(labels)==y
