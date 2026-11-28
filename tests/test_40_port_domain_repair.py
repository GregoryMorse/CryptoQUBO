from pathlib import Path
import hashlib
import json
from sat_qubo.integer_qubo_rechart import unimodular_pair_pullback_parts, permute_qubo_coordinates
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy
from scripts.generate_qubo_mod_cache import cache_entry_score


ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / 'research_results/compact_campaign_20261001'


def read(relative):
    return json.loads((DIRECTORY / relative).read_text())


def test_exact_two_weight_polynomial_replays_constructive_transfer_and_all_witnesses():
    parent = read('round726/proof_from_cap10.json')
    geometry = read('round735/basis40.json')
    repair = read('round742/two_weights40.json')
    proof = read('round743/proof40Q34.json')
    record = geometry['cases'][0]
    d = record['derivations'][0]
    bare, domains, _ = unimodular_pair_pullback_parts(parent['core_coefficients'], d['pivots'], d['forms'])
    q = tuple(a + sum(w*b for w,b in zip(repair['chosen_domain_weights'], bs))
              for a,bs in zip(bare, zip(*domains)))
    q = permute_qubo_coordinates(q, d['kept_old_axes'])
    assert q == tuple(repair['best_core_coefficients']) == tuple(proof['core_coefficients'])
    assert repair['chosen_domain_weights'] == [8, 6]
    assert repair['case'] == proof['case'] == record['case']
    assert proof['native_audit']['assignments'] == proof['reversed_audit']['assignments'] == 2**25
    assert proof['native_audit']['integer_arithmetic'] and proof['reversed_audit']['integer_arithmetic']
    assert proof['metrics']['maxQ'] == 34
    assert proof['disjoint_leaf']['existing_variables'] == 40
    assert not proof['uniform_linear_compiler_proved']
    for word in record['case']['selected']:
        assert qubo_energy(q, tuple(word >> i & 1 for i in range(25))) == 0


def test_count_first_promotion_preserves_lower_coefficient_pareto_point_and_companions():
    promotion = read('round744/promotion40Q34.json')
    proof_path = DIRECTORY / 'round743/proof40Q34.json'
    assert hashlib.sha256(proof_path.read_bytes()).hexdigest() == promotion['proof_sha256']
    old = load_modular_cache(DIRECTORY / 'round744/catalog_before_port_saving/qubo_mod_n_eq_k.json')
    current = load_modular_cache()
    published = load_modular_cache(DIRECTORY / 'round744/catalog_after_40Q34.json')
    assert cache_entry_score(old[8192,1,False])[:3] == (41,0,10)
    assert cache_entry_score(current[8192,1,False]) <= cache_entry_score(read('round743/proof40Q34.json')['legacy_entry'])
    assert promotion['coefficient_tradeoff_not_hidden']
    assert {k:v for k,v in old.items() if k != (8192,1,False)} == {k:v for k,v in published.items() if k != (8192,1,False)}
    for name, digest in promotion['companion_catalog_hashes'].items():
        assert hashlib.sha256((ROOT / 'sat_qubo/data' / name).read_bytes()).hexdigest() == digest
