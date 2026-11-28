from pathlib import Path
import hashlib,json
import numpy as np
from scripts.certify_counted_core_coefficient_bound import replay
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import features
from scripts.recover_dyadic_zero_lattice import verify_cached_basis
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy

D=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
def read(name):return json.loads((D/name).read_text())


def test_published39Q18_matches_independent_integer_upper_and_exact_fixed_chart_lower():
    promotion=read('round809/promotion39Q18.json');path=D/'round810/proof39Q18_optimal.json';proof=json.loads(path.read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest()==promotion['proof_sha256']
    assert proof['fixed_chart_COPY_maxQ_optimality']['lower_bound']==proof['fixed_chart_COPY_maxQ_optimality']['upper_bound']==18
    bound=read('round807/bound_gauged39.json');assert replay(bound)['integer_maxQ_lower_bound']==18
    assert proof['case']==read('round798/proofcase2.json')['case']
    entry=load_modular_cache(D/'round809/catalog_after_port_saving.json')[8192,1,False]
    assert cache_entry_score(entry)[:3]==(39,0,18)
    assert proof['native_audit']['assignments']==proof['reversed_audit']['assignments']==1<<25
    pairs=set()
    for left,right,unused in entry[5]:
        bits=tuple(left>>i&1 for i in range(entry[0]))+tuple(right>>i&1 for i in range(entry[1]))
        assert not unused and qubo_energy(entry[6],bits)==0
        a=sum(v*b for v,b in zip(entry[2],bits[:entry[0]]))%8192
        b=sum(v*b for v,b in zip(entry[3],bits[entry[0]:]))%8192
        pairs.add((a,b))
    assert pairs=={(a,pow(a,-1,8192))for a in range(1,8192,2)}


def test_full177_dimensional_integer_lattice_has_only_three_parity_constraints_and_exact_index8():
    r=read('round806/cap18.json');_,Z=features(r['case']['selected'],25)
    proof=r['integer_kernel_proof'];assert proof['exact_zero_parameterization']['rref_denominator']==2
    assert proof['congruence']['binary_constraint_rank']==3
    B,volume=verify_cached_basis(r['full_reduced_integer_basis'],Z,proof['native_free_columns'],8)
    assert B.shape==(177,326)and volume==8 and np.all(Z.astype(np.int64)@B.T==0)


def test_atomic_promotion_kept116_other_keys_and_did_not_hide_density_tradeoff():
    before=load_modular_cache(D/'round809/catalog_before_port_saving/qubo_mod_n_eq_k.json')
    after=load_modular_cache(D/'round809/catalog_after_port_saving.json');key=(8192,1,False)
    assert {k:v for k,v in before.items()if k!=key}=={k:v for k,v in after.items()if k!=key}
    assert len(after)==117 and cache_entry_score(after[key])<cache_entry_score(before[key])
    assert cache_entry_score(before[key])[:6]==(39,0,26,1,274,2437)
    assert cache_entry_score(after[key])[:6]==(39,0,18,1,301,1733)
    promotion=read('round809/promotion39Q18.json')
    for name,digest in promotion['companion_catalog_hashes'].items():
        assert digest==read('round776/promotion4096_35Q7.json')['companion_catalog_hashes'][name]
