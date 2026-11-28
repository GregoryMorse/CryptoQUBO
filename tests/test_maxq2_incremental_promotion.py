import json

import pytest

from sat_qubo.modular_cache import save_modular_cache
from scripts.generate_qubo_mod_maxq2_cache import merge_verified_candidates
from scripts.generate_qubo_mod_maxq2_cache import collect_candidates
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.generate_qubo_mod_maxq2_cache import verify_candidate,collect_candidates
from scripts.probe_balanced_prime_power_leaves import ternary_inverse_base_case
from scripts.promote_streaming_leaf import verified_streaming_entry


def test_incremental_maxq2_catalog_audits_new_leaf_and_preserves_old_provenance(tmp_path):
    certificate = ternary_inverse_base_case(1)
    key,entry,_audit = verified_streaming_entry(certificate)
    output = tmp_path / 'maxq2.json'
    save_modular_cache(output,{key:entry})
    payload = json.loads(output.read_text())
    old = payload['entries'][0]
    old.update(source='old-provenance',opaque_metadata={'keep':[1,2,3]})
    output.write_text(json.dumps(payload))
    candidate = tmp_path / 'nine.json'
    candidate.write_text(json.dumps(ternary_inverse_base_case(2)))
    archive = tmp_path / 'archived'
    result = merge_verified_candidates(output,[candidate],output,archive)
    assert result['entries'][0] == old
    assert [record['modulus'] for record in result['entries']] == [3,9]
    assert result['entries'][1]['quality']['max_abs_coefficient'] == 2
    assert result['entries'][1]['quality']['total_variables'] == 8
    assert 'n=9 k=1' in output.with_suffix('.txt').read_text()
    saved = json.loads(next(archive.glob('*.json')).read_text())
    assert saved['modulus'] == 9 and saved['status'] == 'sat'
    assert tuple(saved['coefficients']) == ternary_inverse_base_case(2)['coefficients']


def test_incremental_maxq2_catalog_rejects_forged_sat_without_writing(tmp_path):
    certificate = ternary_inverse_base_case(1)
    key,entry,_audit = verified_streaming_entry(certificate)
    output = tmp_path / 'maxq2.json'
    save_modular_cache(output,{key:entry})
    before = output.read_bytes()
    candidate = tmp_path / 'forged.json'
    forged = ternary_inverse_base_case(2)
    forged['coefficients'] = [0]*len(forged['coefficients'])
    candidate.write_text(json.dumps(forged))
    with pytest.raises(ValueError):
        merge_verified_candidates(output,[candidate],output)
    assert output.read_bytes() == before


@pytest.mark.parametrize('change',[{'left_offset':1},{'coefficients':[0.5]*37}])
def test_incremental_maxq2_catalog_does_not_drop_offsets_or_truncate_coefficients(tmp_path,change):
    certificate = ternary_inverse_base_case(1)
    key,entry,_audit = verified_streaming_entry(certificate)
    output = tmp_path / 'maxq2.json'
    save_modular_cache(output,{key:entry})
    before = output.read_bytes()
    forged = dict(ternary_inverse_base_case(2),**change)
    candidate = tmp_path / 'invalid.json'
    candidate.write_text(json.dumps(forged))
    with pytest.raises(ValueError):
        merge_verified_candidates(output,[candidate],output)
    assert output.read_bytes() == before


def test_bulk_regeneration_preserves_authoritative_archive_provenance(tmp_path):
    source = ternary_inverse_base_case(1)
    key,entry,_audit = verified_streaming_entry(source)
    cache = tmp_path / 'active.json'
    save_modular_cache(cache,{key:entry})
    research = tmp_path / 'research'
    archive = research / 'standalone_verified'
    archive.mkdir(parents=True)
    certificate = dict(ternary_inverse_base_case(2),source='original/verified-nine.json')
    path = archive / 'nine.json'
    path.write_text(json.dumps(certificate))
    candidates = collect_candidates(cache,research)
    assert candidates[9][0]['source'] == 'original/verified-nine.json'


@pytest.mark.parametrize('change',[{'left_offset':1},{'coefficients':[0.5]*37}])
def test_bulk_import_does_not_accept_offsets_or_truncated_coefficients(tmp_path,change):
    key,entry,_audit = verified_streaming_entry(ternary_inverse_base_case(1))
    cache = tmp_path / 'active.json'
    save_modular_cache(cache,{key:entry})
    path = tmp_path / 'invalid-nine.json'
    path.write_text(json.dumps(dict(ternary_inverse_base_case(2),**change)))
    assert 9 not in collect_candidates(cache,tmp_path / 'missing-research',[path])


def test_inventory_refresh_preserves_all_records_and_updates_missing_comparison(tmp_path):
    key,entry,_audit = verified_streaming_entry(ternary_inverse_base_case(1))
    output = tmp_path / 'maxq2.json'
    save_modular_cache(output,{key:entry})
    payload = json.loads(output.read_text())
    payload['entries'][0].update(source='retain-this',opaque_metadata={'proof':'unchanged'})
    output.write_text(json.dumps(payload))
    previous_records = payload['entries']
    active = tmp_path / 'active.json'
    key9,entry9,_audit = verified_streaming_entry(ternary_inverse_base_case(2))
    save_modular_cache(active,{key:entry,key9:entry9})
    result = refresh_inventory(output,active)
    assert result['entries'] == previous_records
    assert result['coverage_ledger']['missing_moduli'] == [9]
    text = output.with_suffix('.txt').read_text()
    assert 'source=retain-this' in text
    assert 'n=9 k=1 prime-power=3^2 status=missing production-vars=8 production-max|Q|=2' in text


def test_finite_affine_wrapper_candidate_requires_exact_reproduction(tmp_path):
    key,entry,_audit=verified_streaming_entry(ternary_inverse_base_case(1))
    cache=tmp_path/'active.json'
    save_modular_cache(cache,{key:entry})
    candidate=next(c for c in collect_candidates(cache,tmp_path/'absent')[256]
                   if c.get('verification_method')=='finite-affine-two-port-composition')
    compiled=verify_candidate(candidate)
    assert max(map(abs,compiled[6]))==2 and sum(v!=0 for v in compiled[6])==36
    forged=dict(candidate,coefficients=(candidate['coefficients'][0]+1,*candidate['coefficients'][1:]))
    with pytest.raises(ValueError,match='does not reproduce exactly'):
        verify_candidate(forged)


def test_registered_ternary81_q2_wrapper_cannot_bypass_coefficient_identity(tmp_path):
    key,entry,_audit=verified_streaming_entry(ternary_inverse_base_case(1))
    cache=tmp_path/'active.json';save_modular_cache(cache,{key:entry})
    candidate=next(c for c in collect_candidates(cache,tmp_path/'absent')[81]
                   if c.get('verification_method')=='finite-ternary-gauge-two-port-composition')
    assert len(candidate['left_basis'])+len(candidate['right_basis'])==21
    forged=dict(candidate,coefficients=(candidate['coefficients'][0]+1,*candidate['coefficients'][1:]))
    with pytest.raises(ValueError,match='does not reproduce exactly'):verify_candidate(forged)


def test_new_ternary81_strict_catalog_is_exactly_the_solver_free_full_interface_compiler():
    from pathlib import Path
    from sat_qubo.modular_cache import load_modular_cache
    from sat_qubo.ternary_radix_qubo import direct_power_three_wrapped_affine_unit_product_qubo_q2
    root=Path(__file__).resolve().parents[1]
    cached=load_modular_cache(root/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json')[81,1,False]
    problem,encoding=direct_power_three_wrapped_affine_unit_product_qubo_q2(4)
    assert cached[0]+cached[1]==21 and not cached[7]
    assert tuple(cached[2])==problem.left_basis and tuple(cached[3])==problem.right_basis
    assert tuple(cached[6])==encoding.coefficients
    assert len(cached[5])==len(encoding.zero_witnesses)==128
    assert max(map(abs,cached[6]))==2


def test_large_compiler_dyadic_entry_still_uses_its_verified_composition_lane(tmp_path):
    key,entry,_audit=verified_streaming_entry(ternary_inverse_base_case(1))
    cache=tmp_path/'active.json';save_modular_cache(cache,{key:entry})
    candidate=next(c for c in collect_candidates(cache,tmp_path/'absent')[512]
                   if c.get('verification_method')=='solver-free-dyadic-tile-composition')
    compiled=verify_candidate(candidate)
    assert compiled[0]+compiled[1]==22 and max(map(abs,compiled[6]))==2
