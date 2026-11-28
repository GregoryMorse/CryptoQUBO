from copy import deepcopy
from pathlib import Path
import json
import shutil
import pytest
from scripts.publish_conditioned_prime_gains import reviewed_gain,canonical_entry
from sat_qubo.modular_cache import load_modular_cache
import scripts.publish_conditioned_prime_gains as publisher

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
SOURCE='f1ea2c80c6b0a3bea2b675d5b969986fe011e6a7ee9e15a52f315de862e8e03a'


def test_real_prime_gain_is_recomputed_on_the_entire_integer_cube():
    data=json.loads((D/'round827/proof53.json').read_text())
    old=load_modular_cache(D/'round809/catalog_after_port_saving.json')[53,1,False]
    key,entry,audit=reviewed_gain(data,old,SOURCE)
    assert key==(53,1,False)and max(map(abs,entry[6]))==47
    assert audit['covered_semantics']==52 and audit['minimum_invalid_energy']>=1
    assert audit['integer_arithmetic']and audit['assignments']==1<<16
    assert canonical_entry(entry)==canonical_entry(data['legacy_entry'])
    corrupt=deepcopy(data);corrupt['legacy_entry'][6][-1]+=1
    with pytest.raises(ValueError):reviewed_gain(corrupt,old,SOURCE)


def test_a_valid_flag_cannot_override_changed_source_or_changed_radices():
    data=json.loads((D/'round827/proof61.json').read_text())
    old=load_modular_cache(D/'round809/catalog_after_port_saving.json')[61,1,False]
    with pytest.raises(ValueError,match='source-bound'):reviewed_gain(data,old,'0'*64)
    corrupt=deepcopy(data);corrupt['legacy_entry'][2][0]+=1
    with pytest.raises(ValueError,match='unchanged'):reviewed_gain(corrupt,old,SOURCE)


def test_zero_witness_order_is_not_confused_with_a_different_polynomial():
    data=json.loads((D/'round827/proof53.json').read_text())['legacy_entry']
    reordered=deepcopy(data);reordered[5].reverse()
    assert canonical_entry(data)==canonical_entry(reordered)


def test_full_publication_archives_and_preserves_unrelated_entries_in_an_isolated_copy(monkeypatch,tmp_path):
    destination=tmp_path/'sat_qubo/data';destination.mkdir(parents=True)
    source=D/'round809/catalog_after_port_saving.json';cache=destination/'qubo_mod_n_eq_k.json'
    shutil.copy2(source,cache)
    repo=D.parents[1]
    for name in('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json'):
        shutil.copy2(repo/'sat_qubo/data'/name,destination/name)
    cache.with_suffix('.txt').write_text('isolated previous summary\n')
    monkeypatch.setattr(publisher,'DEFAULT_MODULAR_CACHE',cache)
    monkeypatch.setattr(publisher,'ROOT',tmp_path)
    report=publisher.run([D/'round827/proof53.json'],tmp_path/'promotion/result.json',SOURCE)
    assert report['status']=='verified_prime_catalog_gains_published'
    before=load_modular_cache(source);after=load_modular_cache(cache)
    assert max(map(abs,after[53,1,False][6]))==47
    assert all(canonical_entry(v)==canonical_entry(after[k])for k,v in before.items()if k!=(53,1,False))
    assert (tmp_path/'promotion/catalog_before_conditioned_prime_polish/qubo_mod_n_eq_k.json').read_bytes()==source.read_bytes()
    assert (tmp_path/'promotion/catalog_after_conditioned_prime_polish.json').read_bytes()==cache.read_bytes()
