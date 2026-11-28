import numpy as np
import pytest
from scripts.probe_shared_counted_state_cell import projection, cube, instantiate
from scripts.search_free_orbit_fiber_rechart import contracted_domain
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def identical_group(source, pair):
    axes = contracted_domain(source)['axes']
    return tuple(i for i in axes if (source['left_weights'][i], source['right_weights'][i]) == pair)


@pytest.mark.parametrize('modulus', [512,1024,2048])
def test_binary_count_digits_and_absorption_preserve_every_unit_coset(modulus):
    source = compile_shared_inverse_leaf(modulus); group = identical_group(source,(modulus//2,0))
    projected = projection(source,group); F, semantic, required, labels = cube(projected)
    assert np.all(semantic[required])
    assert set(map(int,labels[required])) == set(range(1,modulus//8,2))
    assert len(projected['absorbed_digit_columns']) == 1
    assert projected['prefix_variables'] == source['variables']-3-len(group)+len(group).bit_length()
    leaf = instantiate(projected,(0,)*F.shape[1])
    assert leaf['auxiliary_bits'] == 0
    assert all(a or b for a,b in zip(leaf['left_weights'],leaf['right_weights']))


def test_quarter_weight_counter_has_two_genuine_radix_digits_without_absorption():
    source = compile_shared_inverse_leaf(1024); group = identical_group(source,(768,0))
    assert len(group) == 2
    projected = projection(source,group)
    assert projected['left'][-2:] == (768,512)
    assert projected['right'][-2:] == (0,0)
    assert not projected['absorbed_digit_columns']


def test_single_coordinate_control_is_only_a_reordering():
    source = compile_shared_inverse_leaf(256); axes = contracted_domain(source)['axes']; projected = projection(source,(axes[0],))
    assert projected['prefix_variables']+3 == source['variables']
    F, semantic, required, labels = cube(projected)
    assert np.all(semantic[required]) and len(projected['prefix_words']) == 16


def test_mixed_decoder_vector_group_is_rejected():
    source = compile_shared_inverse_leaf(512)
    with pytest.raises(ValueError):
        projection(source,(0,1))
