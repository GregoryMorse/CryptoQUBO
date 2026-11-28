import math
import pytest
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,residues
from scripts.audit_partial_alias_candidate import gray_audit


@pytest.mark.parametrize('modulus,cap,variables,maxQ,edges',[
    (13,None,5,2,10),(17,None,7,2,18),(19,None,7,4,18),
    (23,None,9,5,27),(23,3,10,2,31),(29,None,9,6,35),(31,None,10,32,42),
    (37,None,11,13,50),(43,None,13,72,72),(47,None,13,13,71),(243,None,13,7,47)])
def test_signed_NAE_projection_gains_are_independently_verified(modulus,cap,variables,maxQ,edges):
    leaf=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
    assert leaf['variables']==variables and leaf['auxiliary_bits']==0
    assert metrics(leaf)['maxQ']==maxQ and metrics(leaf)['quadratic_terms']==edges
    assert metrics(leaf)['maxh']==0
    if modulus in (43,47):
        # These charts now have independently reoptimized separators, not
        # the archived projection's polynomial. Do not retain stale source
        # restriction/audit metadata merely to satisfy the old schema.
        assert leaf['original_zero_chart_preserved']
        assert leaf['coefficient_polish_parent_fingerprint']
        assert leaf['source_decoder_provenance'].startswith('Archived pre-refresh catalog entry')
    else:
        assert leaf['coordinate_projection_is_NOT_a_quadratic_energy_restriction']
    assert leaf['source_polynomial_restriction_claimed']is False
    assert 'aliases'not in leaf and 'mapped_source_zero_words'not in leaf
    assert leaf['verification']['complete_cube_assignments']==1<<variables
    scalar=gray_audit(leaf)
    assert scalar['all_zero_words']==leaf['verification']['all_zero_words']


@pytest.mark.parametrize('modulus,new_L1,edges',[(43,2536,72),(47,544,71)])
def test_prime_polish_descendants_preserve_the_archived_chart_without_false_energy_provenance(modulus,new_L1,edges):
    import json
    from pathlib import Path
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    root=Path(__file__).resolve().parents[1]
    archived=json.loads((root/'research_results/compact_campaign_20261001/round2364/catalog_before.json').read_bytes())
    old=next(e for e in archived['entries'] if e['modulus']==modulus)
    leaf=compile_shared_inverse_leaf(modulus)
    assert inverse_leaf_fingerprint(old)==leaf['coefficient_polish_parent_fingerprint']
    assert leaf['variables']==old['variables']==13
    for side in ('left','right'):
        assert leaf[side+'_offset']==old[side+'_offset']
        assert tuple(leaf[side+'_weights'])==tuple(old[side+'_weights'])
    assert metrics(leaf)['maxQ']==metrics(old)['maxQ']
    assert metrics(leaf)['nnz']==metrics(old)['nnz']
    assert metrics(leaf)['L1']==new_L1<metrics(old)['L1']
    assert metrics(leaf)['quadratic_terms']==edges
    assert set(gray_audit(old)['all_zero_words'])<=set(gray_audit(leaf)['all_zero_words'])
    assert leaf['source_polynomial_restriction_claimed']is False


def test_variable_first_and_explicit_coefficient_cap_frontiers_are_distinct():
    cases=[(13,None,5,2),(13,2,5,2),(17,None,7,2),(17,3,7,2),(17,2,7,2),
        (19,None,7,4),(19,2,8,2),(19,3,8,2),(19,4,7,4),
        (23,None,9,5),(23,4,10,2),(23,3,10,2),(23,2,10,2),
        (29,None,9,6),(29,4,11,4),(29,5,10,5),(29,6,9,6),(29,8,9,6),(29,9,9,6),(29,10,9,6),
        (31,None,10,32),(31,18,11,18),(31,31,11,18),(31,32,10,32),
        (37,None,11,13),(37,10,12,10),(37,12,12,10),(37,13,11,13),(37,14,11,13),(37,23,11,13),
        (43,None,13,72),(43,16,14,16),(43,64,14,16),(43,71,14,16),(43,72,13,72),(43,196,13,72),(43,197,13,72),
        (47,None,13,13),(47,13,13,13),(47,16,13,13),(47,27,13,13),(47,28,13,13),(47,30,13,13),(47,31,13,13),
        (243,None,13,7),(243,9,13,7),(243,6,14,3),(243,3,14,3),(729,None,21,8),(729,5,22,5)]
    for modulus,cap,variables,maxQ in cases:
        leaf=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
        assert(leaf['variables'],metrics(leaf)['maxQ'])==(variables,maxQ)


@pytest.mark.parametrize('modulus,cap',[(13,None),(17,None),(19,None),(23,None),(23,3),
    (29,None),(31,None),(37,None),(43,None),(47,None),(243,None)])
def test_new_chart_unit_scaling_preserves_offsets_energy_and_complete_coverage(modulus,cap):
    parent=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
    for target in(2,modulus-1):
        leaf=compile_shared_inverse_leaf(modulus,target,coefficient_cap=cap)
        assert leaf['coefficients']==parent['coefficients']
        assert leaf['right_offset']==target*parent['right_offset']%modulus
        actual={residues(leaf,[(word>>i)&1 for i in range(leaf['variables'])])
            for word in parent['verification']['all_zero_words']}
        assert actual=={(a,target*pow(a,-1,modulus)%modulus)for a in range(modulus)if math.gcd(a,modulus)==1}
    if modulus==243:
        with pytest.raises(ValueError,match='unit targets'):compile_shared_inverse_leaf(modulus,3)


def test_Q2_17_point_is_bound_to_its_exact_constructive_affine_parent():
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    from scripts.compile_affine_source_quotients import compile_quotient
    from tests.shared_inverse_ancestor_fixtures import ancestor17_Q2_8_variables
    leaf=ancestor17_Q2_8_variables()
    parent=leaf['integer_affine_source_parent']
    proposal=leaf['source_coordinate_proposal']
    assert proposal['source_variables']==parent['variables'] and proposal['proposed_variables']==8
    assert proposal['source_fingerprint']==inverse_leaf_fingerprint(parent)
    rebuilt=compile_quotient(parent,proposal['retained_source_coordinates'])
    assert rebuilt is not None
    proof=leaf['integer_affine_constructor_certificate']
    assert list(rebuilt[1]['coefficients'])==proof['coefficients']
    assert leaf['verification']['unit_pairs']==16
    assert leaf['verification']['complete_cube_assignments']==256


def test_new_37_dominates_the_legacy_entry_without_claiming_coefficient_optimality():
    from scripts.seed_verified_disjoint_inverse_parents import literal_parent
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    old=literal_parent(37,load_modular_cache()[37,1,False])
    assert (old['variables'],metrics(old)['maxQ'])==(12,23)
    leaf=compile_shared_inverse_leaf(37,coefficient_cap=23)
    assert (leaf['variables'],metrics(leaf)['maxQ'])==(11,13)
    assert inverse_leaf_fingerprint(leaf)!=inverse_leaf_fingerprint(old)
    assert leaf['global_minimality_proved']is False
    low=compile_shared_inverse_leaf(37,coefficient_cap=12)
    assert (low['variables'],metrics(low)['maxQ'])==(12,10)
    assert low['auxiliary_bits']==0 and metrics(low)['maxh']==0
    with pytest.raises(ValueError):compile_shared_inverse_leaf(37,coefficient_cap=9)


def test_new_47_dominates_legacy_without_altering_it_or_faking_Q2():
    from scripts.seed_verified_disjoint_inverse_parents import literal_parent
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    low=compile_shared_inverse_leaf(47,coefficient_cap=16)
    original=literal_parent(47,load_modular_cache()[47,1,False])
    assert (original['variables'],metrics(original)['maxQ'])==(14,16)
    assert (low['variables'],metrics(low)['maxQ'])==(13,13)
    assert inverse_leaf_fingerprint(low)!=inverse_leaf_fingerprint(original)
    assert gray_audit(original)['all_zero_words']==original['verification']['all_zero_words']
    with pytest.raises(ValueError):compile_shared_inverse_leaf(47,coefficient_cap=12)
    with pytest.raises(ValueError):compile_shared_inverse_leaf(47,coefficient_cap=2)


@pytest.mark.parametrize('modulus,cap,variables',[(31,18,11),(43,16,14)])
def test_new_ANY_prime_compactions_preserve_exact_lower_coefficient_legacy_options(modulus,cap,variables):
    from scripts.seed_verified_disjoint_inverse_parents import literal_parent
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    low=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
    original=literal_parent(modulus,load_modular_cache()[modulus,1,False])
    assert low['variables']==variables and inverse_leaf_fingerprint(low)==inverse_leaf_fingerprint(original)
    with pytest.raises(ValueError):compile_shared_inverse_leaf(modulus,coefficient_cap=2)


def test_29_improved_coefficient_variant_keeps_the_variable_first_primary():
    from scripts.seed_verified_disjoint_inverse_parents import literal_parent
    from sat_qubo.modular_cache import load_modular_cache
    old=literal_parent(29,load_modular_cache()[29,1,False])
    low=compile_shared_inverse_leaf(29,coefficient_cap=4)
    assert (old['variables'],metrics(old)['maxQ'])==(11,8)
    assert (low['variables'],metrics(low)['maxQ'])==(11,4)
    assert low['auxiliary_bits']==0 and metrics(low)['maxh']==0
    assert gray_audit(low)['all_zero_words']==low['verification']['all_zero_words']
    primary=compile_shared_inverse_leaf(29)
    assert (primary['variables'],metrics(primary)['maxQ'])==(9,6)
    cap5=compile_shared_inverse_leaf(29,coefficient_cap=5)
    assert (cap5['variables'],metrics(cap5)['maxQ'])==(10,5)
