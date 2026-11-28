"""Publish independently audited unchanged-radix metric gains, with fresh audit."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def reviewed(data,old,expected_sha):
    p=data.get('modulus');n=int(old[0])+int(old[1])
    if(data.get('format')!='cryptoqubo.independent-metric-prime-gain.v1'
       or data.get('status')!='integer_prime_metric_gain_independently_verified'
       or p not in(71,73,79)or data.get('source_catalog_sha256')!=expected_sha
       or data.get('original_entry')!=canonical_entry(old)
       or data.get('auxiliary_bits')or data.get('left_offset')or data.get('right_offset')
       or not data.get('both_full_residue_interfaces_recomputed')or not data.get('every_actual_raw_zero_rebuilt')):
        raise ValueError('reviewed source-bound metric prime proof required')
    entry=data['legacy_entry']
    if entry[:5]!=canonical_entry(old)[:5]or entry[7]or any(type(v)is not int for v in entry[6]):
        raise ValueError('unchanged disjoint radices and exact zero-auxiliary coefficients required')
    for name in('source_Gray_integer_audit','candidate_Gray_integer_audit','reversed_half_cube_integer_audit'):
        a=data[name]
        if a['status']!='verified'or not a['integer_arithmetic']or a['assignments']!=1<<n:
            raise ValueError('complete independent integer cube audit records required')
    key,fresh,audit=verified_streaming_entry(dict(status='sat',mode='product',modulus=p,target=1,
        auxiliary_bits=0,left_basis=entry[2],right_basis=entry[3],coefficients=entry[6]))
    if key!=(p,1,False)or audit['covered_semantics']!=p-1 or canonical_entry(fresh)!=entry or cache_entry_score(fresh)>=cache_entry_score(old):
        raise ValueError('fresh exhaustive audit or strict catalog comparison failed')
    return key,fresh,audit


def run(proofs,output,expected_sha):
    if sha(DEFAULT_MODULAR_CACHE)!=expected_sha:raise ValueError('main catalog changed since reviewed source')
    if output.exists():raise ValueError('immutable promotion output already exists')
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);after=dict(before);changes=[];keys=set()
    for path in proofs:
        data=json.loads(path.read_text());key=(data.get('modulus'),1,False)
        if key not in before or key in keys:raise ValueError('distinct existing reviewed prime entries required')
        key,entry,audit=reviewed(data,before[key],expected_sha);keys.add(key);after[key]=entry
        changes.append(dict(modulus=key[0],old_score=cache_entry_score(before[key]),new_score=cache_entry_score(entry),
            proof=path.as_posix(),proof_sha256=sha(path),fresh_publisher_assignments=1<<(entry[0]+entry[1]),
            fresh_covered_unit_pairs=audit['covered_semantics'],variables_and_radices_unchanged=True,auxiliaries=0))
    if not changes:raise ValueError('actual verified improvements required')
    reject_inefficient_entries(after)
    archive=output.parent/'catalog_before_metric_prime_gains';archive.mkdir(parents=True,exist_ok=True)
    companions=[ROOT/'sat_qubo/data'/name for name in('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    companion_hashes={p.name:sha(p)for p in companions}
    snapshot=output.parent/'catalog_after_metric_prime_gains.json'
    if snapshot.exists():raise ValueError('immutable after-snapshot already exists')
    for path in(DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists()and sha(target)!=sha(path):raise ValueError('refusing to overwrite a different archived catalog')
        if not target.exists():shutil.copy2(path,target)
    if sha(DEFAULT_MODULAR_CACHE)!=expected_sha:raise ValueError('concurrent catalog edit before publication')
    save_modular_cache(DEFAULT_MODULAR_CACHE,after);shutil.copy2(DEFAULT_MODULAR_CACHE,snapshot)
    refresh_inventory(companions[0],DEFAULT_MODULAR_CACHE)
    actual=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if {k:canonical_entry(v)for k,v in before.items()if k not in keys}!={k:canonical_entry(v)for k,v in actual.items()if k not in keys}:
        raise AssertionError('unrelated catalog entries changed')
    if companion_hashes!={p.name:sha(p)for p in companions}:raise AssertionError('companion JSON leaf records changed')
    if any(canonical_entry(actual[k])!=canonical_entry(after[k])for k in keys):raise AssertionError('published serialization differs')
    result=dict(format='cryptoqubo.metric-prime-gain-publication.v1',status='verified_metric_prime_gains_published',
        changes=changes,catalog_entries=len(actual),old_main_sha256=expected_sha,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        companion_JSON_hashes=companion_hashes,unrelated_entries_preserved=True,
        previous_points_archived=archive.as_posix(),after_snapshot=snapshot.as_posix(),
        main_and_maxQ2_comparison_TXT_regenerated=True,goal_status='active',uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proofs',type=Path,nargs='+',required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--expected-json-sha256',required=True)
    a=parser.parse_args();run(a.proofs,a.output,a.expected_json_sha256)
