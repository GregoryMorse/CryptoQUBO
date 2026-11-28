import numpy as np
import pytest
from scripts.search_free_orbit_fiber_rechart import contracted_domain, minimum_high_lift_decoder, trace_difference_intersection
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, metrics, verify_shared_leaf


@pytest.mark.parametrize('modulus', [64, 128, 256, 512, 1024, 2048])
def test_all_trace_root_difference_intersection_is_exactly_high_subgroup(modulus):
    assert trace_difference_intersection(modulus) == set(range(0, modulus, modulus//8))


@pytest.mark.parametrize('modulus, choices', [(128, 12), (256, 32), (512, 80), (1024, 192)])
def test_exact_high_cube_contraction_and_identity_matching(modulus, choices):
    domain = contracted_domain(compile_shared_inverse_leaf(modulus)); geometry = domain['geometry']
    assert len(domain['prefix']['words']) == modulus//16
    assert geometry['count'] == choices
    assert domain['source_assignment_choices'] == 64*choices
    assert np.all(geometry['row_matrix'] @ geometry['start'] == 1)
    assert np.all(geometry['column_matrix'] @ geometry['start'] == 1)
    assert np.all(geometry['target_matrix'] @ geometry['start'] == 0)


@pytest.mark.parametrize('modulus', [128, 256, 512, 1024])
def test_canonical_minimum_high_lifts_preserve_exact_leaf_and_no_aux(modulus):
    source = compile_shared_inverse_leaf(modulus); domain = contracted_domain(source)
    candidate = minimum_high_lift_decoder(source, domain, (0,) * (len(domain['axes'])+1))
    audit = verify_shared_leaf(candidate)
    assert audit['status'] == 'verified' and audit['unit_pairs'] == modulus//2
    assert candidate['coefficients'] == source['coefficients']
    assert candidate['auxiliary_bits'] == 0
    assert metrics(candidate)['shared_decoder_ports'] <= metrics(source)['shared_decoder_ports']


def test_changed_low_labels_are_not_silently_accepted_as_semantic_leaf():
    source = compile_shared_inverse_leaf(512); domain = contracted_domain(source)
    candidate = minimum_high_lift_decoder(source, domain, (1,) + (0,) * len(domain['axes']))
    with pytest.raises(ValueError):
        verify_shared_leaf(candidate)


def test_no_selected_section_or_trace_changing_free_axes_allowed():
    source = compile_shared_inverse_leaf(512)
    bad = dict(source, left_weights=tuple(v+(1 if i == 5 else 0) for i, v in enumerate(source['left_weights'])))
    with pytest.raises(ValueError):
        contracted_domain(bad)


@pytest.mark.parametrize('modulus', [128, 256, 512, 1024])
def test_integer_minor_inverse_and_complete_seed_parameterization(modulus):
    from scripts.search_free_orbit_fiber_rechart import enumeration_basis
    domain = contracted_domain(compile_shared_inverse_leaf(modulus)); selected, options, inverse, count = enumeration_basis(domain)
    C = domain['step']//4
    assert np.array_equal(domain['prefix']['chart'][selected] @ inverse % C, np.eye(len(selected), dtype=np.int64))
    assert count == np.prod([len(options[i]) for i in selected])
    assert all(0 in choices for choices in options)
    assert count <= 2**20


@pytest.mark.parametrize('modulus', [128, 256, 512])
def test_exact_copy_quality_matches_production_compositional_compiler(modulus):
    from scripts.search_free_orbit_fiber_rechart import copied_quality
    from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
    from scripts.polish_streaming_fixed_leaf import score
    source = compile_shared_inverse_leaf(modulus); result = compile_copy_compositional_leaf(source)
    assert copied_quality(source) == (result['existing_variables'], *score(result['coefficients']))


def test_integer_only_small_replay_is_exhaustive_and_does_not_change_physical_count(tmp_path):
    from scripts.search_free_orbit_fiber_rechart import enumerate_decoders
    source = compile_shared_inverse_leaf(128)
    result = enumerate_decoders(source, tmp_path/'exact_replay.json', seconds=5)
    assert result['exact_enumeration_complete'] and result['complete_bijective_charts'] > 0
    assert not result['numerical_solver_invoked']
    assert result['best_disjoint_COPY_quality'][0] == 15
