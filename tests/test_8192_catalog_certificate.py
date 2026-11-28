from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy
from scripts.generate_qubo_mod_cache import reject_inefficient_entries
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.factoring_qubo import get_qubo_ilp_mul_mod_n_eq_k


def test_published8192_zero_words_cover_all_units_with_full_physical_count():
    cache = load_modular_cache(); entry = cache[8192, 1, False]
    assert get_qubo_ilp_mul_mod_n_eq_k(8192, 1, square=False) == entry
    retargeted = get_qubo_ilp_mul_mod_n_eq_k(8192, 3, square=False)
    assert retargeted[6] == entry[6]
    assert retargeted[3] == tuple(3*w % 8192 or 8192 for w in entry[3])
    # Variable-first primary point. The earlier42/Q16 and44/Q6 formulas
    # remain independently proved coefficient alternatives, not discarded.
    assert cache_entry_score(entry) <= (41, 0, 27, 1, 215, 1242, 28)
    assert not entry[4] and not entry[7]
    assert len(entry[5]) == 4096
    pairs = set()
    for left, right, output in entry[5]:
        assert output == 0
        bits = tuple(left >> j & 1 for j in range(entry[0])) + tuple(right >> j & 1 for j in range(entry[1]))
        assert qubo_energy(entry[6], bits) == 0
        x = sum(w*b for w,b in zip(entry[2],bits[:entry[0]])) % 8192
        y = sum(w*b for w,b in zip(entry[3],bits[entry[0]:])) % 8192
        assert x*y % 8192 == 1
        pairs.add((x,y))
    assert pairs == {(x,pow(x,-1,8192)) for x in range(1,8192,2)}
    reject_inefficient_entries(cache)


def test_port_saving_publication_kept_other_entries_and_coefficient_alternative():
    from pathlib import Path
    import hashlib,json
    root=Path(__file__).resolve().parents[1]
    directory=root/'research_results/compact_campaign_20261001/round694'
    proof=json.loads((directory/'independent41Q27_proof.json').read_text())
    report=json.loads((directory/'promotion.json').read_text())
    previous=load_modular_cache(directory/'catalog_before_port_saving/qubo_mod_n_eq_k.json')
    current=load_modular_cache()
    published=load_modular_cache(root/'research_results/compact_campaign_20261001/round695/catalog_after_port_saving.json')
    assert cache_entry_score(previous[8192,1,False])[:3]==(42,0,16)
    assert cache_entry_score(current[8192,1,False])<=cache_entry_score(proof['legacy_entry'])
    assert {k:v for k,v in previous.items() if k!=(8192,1,False)}=={k:v for k,v in published.items() if k!=(8192,1,False)}
    assert report['strict_maxQ2_catalog_unchanged'] and report['shared_catalog_unchanged']
    for name,digest in report['companion_catalog_hashes'].items():
        assert hashlib.sha256((root/'sat_qubo/data'/name).read_bytes()).hexdigest()==digest
