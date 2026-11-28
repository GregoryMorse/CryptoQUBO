from pathlib import Path
import hashlib,json
from scripts.probe_affine_root_product_carry import transport_root_pool
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.certify_counted_core_coefficient_bound import replay
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy

ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'research_results/compact_campaign_20261001'


def read(name):return json.loads((D/name).read_text())


def test_spectral_pool_is_complete_finite_and_contains_all_previous_functions_plus52():
    census=read('round753/all_roots.json');case=census['case'];forms={(c,tuple(row)) for c,row in census['root_functions']}
    assert census['status']=='complete_exact_integer_affine_root_enumeration'
    assert len(forms)==392 and census['proof']['integer_spectrum_entries']==2**24
    old=read('round735/basis40_cone.json');geometry=read('round735/basis40.json')['cases'][0]
    prior=transport_root_pool([c['root'] for c in old['cells']],25,geometry['derivations'][0])
    assert len(prior)==340 and prior<=forms and len(forms-prior)==52
    for c,row in forms:
        assert 2*c+sum(row)==1
        assert all(c+sum(a*(w>>i&1) for i,a in enumerate(row)) in (0,1) for w in case['selected'])
    reverse=read('round763/reversed_spectral_proof.json')
    assert reverse['status']=='complete_root_census_transport_and_reverse_replay_verified'
    assert reverse['root_count']==392


def test_both_new_physical_polynomials_cover_every_unit_pair_in_immutable_catalog():
    snapshot=load_modular_cache(D/'round776/catalog_after_port_saving.json')
    for modulus,count,cap,filename in ((8192,39,26,'round767/proof39Q26.json'),(4096,35,7,'round775/proof4096_35Q7.json')):
        proof=read(filename);entry=snapshot[modulus,1,False]
        assert cache_entry_score(entry)[:3]==(count,0,cap)
        assert proof['disjoint_leaf']['existing_variables']==count and proof['metrics']['maxQ']==cap
        assert proof['native_audit']['assignments']==proof['reversed_audit']['assignments']==1<<proof['case']['width']
        assert proof['native_audit']['integer_arithmetic'] and proof['reversed_audit']['integer_arithmetic']
        assert proof.get('all_unit_pairs_and_full_residue_interfaces_verified',modulus==8192)
        pairs=set()
        for left,right,output in entry[5]:
            assert not output
            bits=tuple(left>>i&1 for i in range(entry[0]))+tuple(right>>i&1 for i in range(entry[1]))
            assert qubo_energy(entry[6],bits)==0
            a=sum(v*b for v,b in zip(entry[2],bits[:entry[0]]))%modulus
            b=sum(v*b for v,b in zip(entry[3],bits[entry[0]:]))%modulus
            assert a*b%modulus==1;pairs.add((a,b))
        assert pairs=={(a,pow(a,-1,modulus))for a in range(1,modulus,2)}


def test_each_atomic_promotion_kept_other_keys_and_companion_JSON_unchanged():
    for round_number,modulus,filename in ((768,8192,'promotion39Q26.json'),(769,4096,'promotion4096_35Q12.json'),(776,4096,'promotion4096_35Q7.json')):
        prefix=f'round{round_number}'
        promotion=read(prefix+'/'+filename)
        before=load_modular_cache(D/prefix/'catalog_before_port_saving/qubo_mod_n_eq_k.json')
        after_path=D/prefix/'catalog_after_port_saving.json';after=load_modular_cache(after_path)
        assert hashlib.sha256(after_path.read_bytes()).hexdigest()==promotion['new_main_sha256']
        assert {k:v for k,v in before.items()if k!=(modulus,1,False)}=={k:v for k,v in after.items()if k!=(modulus,1,False)}
        assert cache_entry_score(after[modulus,1,False])<cache_entry_score(before[modulus,1,False])
        assert promotion['companion_catalog_hashes']==read('round776/promotion4096_35Q7.json')['companion_catalog_hashes']
    bound=replay(read('round767/bound39.json'))
    assert bound['integer_maxQ_lower_bound']==18 and bound['strict_integer_gap']==4


def test_live_companion_catalogs_still_match_last_atomic_promotion():
    # Kept separate from immutable-artifact tests: the native research
    # workspace deliberately has an older DEFAULT catalog. Native regression
    # excludes this live-workspace assertion, not the promotion/proof replay.
    for name,digest in read('round776/promotion4096_35Q7.json')['companion_catalog_hashes'].items():
        assert hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()==digest
