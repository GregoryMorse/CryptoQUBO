"""Publish one exact gauge gain after fresh independent full proof transport.

Only the32768,k1entry may change. Archive old bytes,preserve every unrelated
entry/companionJSON,and regenerate readable inventories. No new variable,
Ising-range,sparsity,or uniform compiler claim follows from a literal-Qgain.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_zero_gauge_frontier import run as verify
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries,admitted_finite_frontier_entry
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(leaf):
    L=tuple(leaf['left_basis']);R=tuple(leaf['right_basis']);split=len(L);mask=(1<<split)-1
    zeros=tuple(sorted((int(w)&mask,int(w)>>split,0)for w in leaf['verification']['all_zero_words']))
    return(len(L),len(R),L,R,(),zeros,list(leaf['coefficients']),[])


def run(base,candidate,output,expected_json_sha256):
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('catalog changed since reviewed source snapshot')
    source_proof=base/'round948/proof32768.json';old_leaf=json.loads(source_proof.read_text())['disjoint_leaf']
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);key=(32768,1,False)
    if canonical_entry(before[key])!=canonical_entry(entry(old_leaf)):raise ValueError('source proof is not the exact current catalog entry')
    snapshot=output.parent/'catalog_after_zero_gauge.json'
    if snapshot.exists()or output.exists():raise ValueError('fresh immutable gauge publication destination required')
    audit=verify(base/'round810/proof39Q18_optimal.json',base/'round848/root845.json',base/'round849/proof16384_47a.json',
        base/'round948/carry8.json',source_proof,candidate,output.parent/'publisher_gauge_replay.json')
    leaf=json.loads(candidate.read_text())['disjoint_leaf'];fresh=entry(leaf)
    if(audit['status']!='verified_exact_boolean_gauge_transport_of_composed_leaf'or audit['candidate_sha256']!=sha(candidate)
            or audit['variables']!=57 or audit['auxiliaries']or audit['maxQ']!=20
            or not audit['maxQ_optimal_within_ALL_bit_complement_gauges']or not admitted_finite_frontier_entry(key,fresh)
            or cache_entry_score(fresh)>=cache_entry_score(before[key])):raise ValueError('strict reviewed gauge improvement not proved')
    updated=dict(before);updated[key]=fresh;reject_inefficient_entries(updated)
    companions=[p for p in DEFAULT_MODULAR_CACHE.parent.glob('qubo_mod_n_eq_k*.json')if p!=DEFAULT_MODULAR_CACHE]
    hashes={p.name:sha(p)for p in companions};archive=output.parent/'catalog_before_zero_gauge';archive.mkdir(parents=True,exist_ok=True)
    for path in(DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists():raise ValueError('refusing to overwrite an archived catalog')
        shutil.copy2(path,target)
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('concurrent catalog edit')
    save_modular_cache(DEFAULT_MODULAR_CACHE,updated);shutil.copy2(DEFAULT_MODULAR_CACHE,snapshot)
    refresh_inventory(DEFAULT_MODULAR_CACHE.with_name('qubo_mod_n_eq_k_maxQ2.json'),DEFAULT_MODULAR_CACHE)
    after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if({k:canonical_entry(v)for k,v in before.items()if k!=key}!={k:canonical_entry(v)for k,v in after.items()if k!=key}
            or canonical_entry(after[key])!=canonical_entry(fresh)or hashes!={p.name:sha(p)for p in companions}):
        raise AssertionError('unrelated catalog entries,companion JSON,or formula roundtrip changed')
    result=dict(format='cryptoqubo.proved-zero-gauge-catalog-promotion.v1',status='strict_literal_maxQ_gauge_improvement_published',
        changes=[dict(modulus=32768,target=1,variables=57,auxiliaries=0,old_score=cache_entry_score(before[key]),new_score=cache_entry_score(fresh),
            maxQ=20,NNZ=audit['NNZ'],L1=audit['L1'],quadratic_terms=audit['quadratic_terms'],max_degree=audit['max_degree'],
            maxh=audit['maxh'],maxJ=audit['maxJ'],candidate=candidate.as_posix(),independent_audit=audit)],
        catalog_entries=len(after),unrelated_entries_preserved=len(after)-1,old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        companion_JSON_unchanged=hashes,archive=archive.as_posix(),immutable_after_snapshot=snapshot.as_posix(),
        readable_main_and_maxQ2_summaries_regenerated=True,physical_Ising_ranges_and_graph_NOT_improved=True,
        maxQ_is_optimal_for_this_formula_under_complement_gauges_NOT_over_all_encodings=True,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(output,result);print({k:result[k]for k in('status','new_main_sha256','catalog_entries')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--candidate',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--expected-json-sha256',required=True)
    a=p.parse_args();run(a.base,a.candidate,a.output,a.expected_json_sha256)
