from pathlib import Path
import hashlib,json,shutil
import scripts.publish_proved_carry_improvement as publisher
from scripts.publish_conditioned_prime_gains import canonical_entry
from sat_qubo.modular_cache import load_modular_cache


def test_publisher_replays_proof_archives_and_preserves_all_other_entries(monkeypatch,tmp_path):
    root=Path(__file__).resolve().parents[1];base=root/'research_results/compact_campaign_20261001'
    original=base/'round859/catalog_after_composed_frontier.json';cache=tmp_path/'data/qubo_mod_n_eq_k.json';cache.parent.mkdir()
    shutil.copy2(original,cache);cache.with_suffix('.txt').write_text('previous inventory\n')
    strict=root/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json';shutil.copy2(strict,cache.with_name(strict.name))
    monkeypatch.setattr(publisher,'DEFAULT_MODULAR_CACHE',cache)
    report=publisher.run(base,base/'round948/carry8.json',base/'round948/proof32768.json',tmp_path/'publication/result.json',hashlib.sha256(original.read_bytes()).hexdigest())
    before=load_modular_cache(original);after=load_modular_cache(cache)
    assert report['changes'][0]['old_score'][-2]==1987 and report['changes'][0]['new_score'][-2]==1983
    assert all(canonical_entry(e)==canonical_entry(after[k]) for k,e in before.items() if k!=(32768,1,False))
    assert (tmp_path/'publication/catalog_before_carry_improvement/qubo_mod_n_eq_k.json').read_bytes()==original.read_bytes()
    assert (tmp_path/'publication/catalog_after_carry_improvement.json').read_bytes()==cache.read_bytes()
    assert cache.with_name(strict.name).read_bytes()==strict.read_bytes()
