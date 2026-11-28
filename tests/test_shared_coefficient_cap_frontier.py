import json
import pytest
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, metrics, SHARED_MAXQ2_CATALOG, inverse_leaf_fingerprint)


def test_new_unit81_compaction_improves_both_frontiers():
    smallest = compile_shared_inverse_leaf(81)
    capped = compile_shared_inverse_leaf(81, coefficient_cap=2)
    assert smallest['variables'] <= 9 and metrics(smallest)['maxQ'] <= 3
    assert capped['variables'] <= 10 and metrics(capped)['maxQ'] <= 2
    assert smallest['verification']['unit_pairs'] == capped['verification']['unit_pairs'] == 54
    assert metrics(smallest)['maxh'] == metrics(capped)['maxh'] == 0
    assert compile_shared_inverse_leaf(81,coefficient_cap=3)['variables']<=9


def test_2048_terminal_reorientation_compacts_the_Q2_frontier():
    smallest = compile_shared_inverse_leaf(2048)
    capped = compile_shared_inverse_leaf(2048, coefficient_cap=2)
    assert smallest['variables'] == capped['variables'] == 19
    assert metrics(smallest)['maxQ'] == metrics(capped)['maxQ'] == 2
    assert inverse_leaf_fingerprint(smallest) == inverse_leaf_fingerprint(capped)
    assert metrics(capped)['nnz'] <= 58 and metrics(capped)['quadratic_terms'] <= 41
    assert capped['auxiliary_bits'] == 0
    assert capped['verification']['unit_pairs'] == 1024
    assert metrics(capped)['maxh'] == 0 and metrics(capped)['maxJ'] == .5
    with pytest.raises(ValueError):
        compile_shared_inverse_leaf(2048, coefficient_cap=1)


def test_profile_is_strictly_bounded_and_published27_is_smaller():
    data = json.loads(SHARED_MAXQ2_CATALOG.read_text(encoding='utf-8'))
    assert data['maximum_absolute_coefficient'] == 2
    assert all(not e['auxiliary_bits'] and max(map(abs, e['coefficients']), default=0) <= 2
               for e in data['entries'])
    leaf = compile_shared_inverse_leaf(27)
    assert leaf['variables'] == 5 and metrics(leaf)['maxQ'] == 1
    assert leaf['verification']['unit_pairs'] == 18
    assert metrics(leaf)['quadratic_terms'] == 3


def test_free9_and_empty2_are_usable_without_positive_cap_or_bits():
    leaf=compile_shared_inverse_leaf(9,coefficient_cap=0)
    assert leaf['variables']==3 and metrics(leaf)['maxQ']==0
    assert leaf['verification']['unit_pairs']==6
    assert len(leaf['verification']['all_zero_words'])==8
    leaf=compile_shared_inverse_leaf(2,coefficient_cap=0)
    assert leaf['variables']==0 and leaf['verification']['unit_pairs']==1
    for bad in (-1,False,1.5):
        with pytest.raises(ValueError):compile_shared_inverse_leaf(9,coefficient_cap=bad)


def test_ANY_polished81_does_not_claim_the_old_energy_alias_identity():
    from scripts.audit_partial_alias_candidate import gray_audit
    leaf=compile_shared_inverse_leaf(81)
    assert leaf['source_polynomial_restriction_claimed'] is False
    assert 'aliases' not in leaf and len(leaf['decoder_source_aliases'])==17
    audit=gray_audit(leaf)
    assert audit['assignments']==1<<leaf['variables'] and audit['unit_pairs']==54
    assert len(audit['all_zero_words'])>=54


def test_default23_never_uses_the_larger_capped_profile_instead_of_known_main():
    from sat_qubo.modular_cache import load_modular_cache
    entry=load_modular_cache()[23,1,False]
    leaf=compile_shared_inverse_leaf(23)
    assert leaf['variables']<=len(entry[2])+len(entry[3])+len(entry[7])
    assert metrics(compile_shared_inverse_leaf(23,coefficient_cap=2))['maxQ']<=2


def test_Q2_23_native_deletions_preserve_every_unit_and_the_smaller_primary():
    from scripts.audit_partial_alias_candidate import gray_audit
    from sat_qubo.shared_inverse_leaf import residues
    leaf=compile_shared_inverse_leaf(23,coefficient_cap=2)
    assert leaf['variables']==10 and leaf['auxiliary_bits']==0
    assert metrics(leaf)==dict(maxQ=2,nnz=38,L1=61,quadratic_terms=31,
        maxh=0,maxJ=.5,max_degree=8,shared_decoder_ports=8)
    assert gray_audit(leaf)['all_zero_words']==leaf['verification']['all_zero_words']
    assert leaf['verification']['complete_cube_assignments']==1024
    assert len(leaf['verification']['all_zero_words'])==22
    assert compile_shared_inverse_leaf(23)['variables']==9
    for k in range(1,23):
        scaled=compile_shared_inverse_leaf(23,k,coefficient_cap=2)
        assert scaled['coefficients']==leaf['coefficients']
        actual={residues(scaled,[(word>>i)&1 for i in range(10)])for word in leaf['verification']['all_zero_words']}
        assert actual=={(x,k*pow(x,-1,23)%23)for x in range(1,23)}


@pytest.mark.parametrize('modulus',[9,27,81])
def test_compact_ternary_unit_scaling_preserves_all_pairs_without_changing_energy(modulus):
    import math
    from sat_qubo.shared_inverse_leaf import residues
    parent=compile_shared_inverse_leaf(modulus)
    for target in range(1,modulus):
        if math.gcd(target,modulus)!=1:continue
        leaf=compile_shared_inverse_leaf(modulus,target)
        assert leaf['coefficients']==parent['coefficients']
        pairs={residues(leaf,[(word>>i)&1 for i in range(leaf['variables'])])
               for word in parent['verification']['all_zero_words']}
        expected={(a,target*pow(a,-1,modulus)%modulus) for a in range(1,modulus)if math.gcd(a,modulus)==1}
        assert pairs==expected
    with pytest.raises(ValueError,match='unit targets'):
        compile_shared_inverse_leaf(modulus,3)


def test_parent_identity_ignores_metadata_not_the_actual_offsets_or_energy():
    leaf = compile_shared_inverse_leaf(8)
    original = inverse_leaf_fingerprint(leaf)
    leaf['unrelated_note'] = 'not part of the mathematical certificate'
    assert inverse_leaf_fingerprint(leaf) == original
    leaf['left_offset'] ^= 1
    assert inverse_leaf_fingerprint(leaf) != original


def test_capped_profile_covers_all_preexisting_strict_cases_and_txt_is_current():
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.shared_inverse_leaf import shared_coefficient_profile_summary
    strict=load_modular_cache(SHARED_MAXQ2_CATALOG.with_name('qubo_mod_n_eq_k_maxQ2.json'))
    known={p for p,k,s in strict if k==1 and not s}
    payload=json.loads(SHARED_MAXQ2_CATALOG.read_text(encoding='utf-8'))
    assert known<={e['modulus']for e in payload['entries']}
    assert SHARED_MAXQ2_CATALOG.with_suffix('.txt').read_text(encoding='utf-8')==shared_coefficient_profile_summary(payload)
    for p in (2,13,17,19,23):
        leaf=compile_shared_inverse_leaf(p,coefficient_cap=2)
        assert metrics(leaf)['maxQ']<=2 and leaf['auxiliary_bits']==0


def test_explicit_cap_selects_generic_frontier_without_changing_default(tmp_path):
    smallest=compile_shared_inverse_leaf(81)
    low=compile_shared_inverse_leaf(81,coefficient_cap=2)
    path=tmp_path/'shared_with_cap_variant.json'
    path.write_text(json.dumps(dict(format='cryptoqubo.shared-inverse-leaf-catalog.v1',
        entries=[smallest],coefficient_frontier_variants=[low])),encoding='utf-8')
    assert compile_shared_inverse_leaf(81,path=path)['variables']==9
    assert compile_shared_inverse_leaf(81,path=path,coefficient_cap=2)['variables']==10
    assert compile_shared_inverse_leaf(81,path=path,coefficient_cap=3)['variables']==9
