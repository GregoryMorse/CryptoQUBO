"""Publish source-bound exact literal-gauge gains after a fresh local replay."""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache,_entry_record,_record_entry
from scripts.audit_zero_offset_catalog_gauges import audit_record
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(candidates,proof,output,expected):
    if output.exists():raise ValueError('immutable publication output exists')
    if sha(DEFAULT_MODULAR_CACHE)!=expected:raise ValueError('production catalog changed')
    C=json.loads(candidates.read_bytes());P=json.loads(proof.read_bytes())
    if(C['catalog_sha256']!=expected or P['source_catalog_sha256']!=expected
       or P['candidate_report_sha256']!=sha(candidates)
       or P['status']!='all_candidates_independently_integer_verified'):
        raise ValueError('source-bound independently audited candidate report required')
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);after=dict(before);changes=[]
    proofs={tuple(row['key']):row for row in P['records']}
    for row in C['records']:
        key=tuple(row['key'])
        if key not in before or key not in proofs:raise ValueError('existing individually audited entry required')
        fresh=json.loads(json.dumps(audit_record(row,before[key],key)))
        if fresh!=proofs[key]:raise ValueError('fresh local full cube/metadata replay differs from server')
        newkey,entry=_record_entry(fresh['rebuilt_entry'])
        if newkey!=key or cache_entry_score(entry)>=cache_entry_score(before[key]):raise ValueError('not a strict policy improvement')
        after[key]=entry
        changes.append(dict(key=list(key),old_score=cache_entry_score(before[key]),new_score=cache_entry_score(entry),
            variables_and_auxiliary_count_unchanged=True,literal_flip_mask=row['literal_flip_mask'],
            fresh_source_and_candidate_cube_assignments=2*fresh['candidate_legacy_Gray_audit']['assignments']))
    if not changes or len(changes)!=len(P['records']):raise ValueError('actual distinct matching gains required')
    reject_inefficient_entries(after)
    archive=output.parent/'catalog_before_literal_gauges';archive.mkdir(parents=True,exist_ok=True)
    for path in(DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists()and sha(target)!=sha(path):raise ValueError('refusing to replace different source archive')
        if not target.exists():shutil.copy2(path,target)
    companions=[ROOT/'sat_qubo/data'/name for name in('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    companion_hashes={p.name:sha(p)for p in companions}
    if sha(DEFAULT_MODULAR_CACHE)!=expected:raise ValueError('concurrent edit before publication')
    save_modular_cache(DEFAULT_MODULAR_CACHE,after)
    refresh_inventory(companions[0],DEFAULT_MODULAR_CACHE)
    actual=load_modular_cache(DEFAULT_MODULAR_CACHE);changed={tuple(r['key'])for r in changes}
    if({k:_entry_record(k,v)for k,v in before.items()if k not in changed}
       !={k:_entry_record(k,v)for k,v in actual.items()if k not in changed}):raise AssertionError('unrelated entries changed')
    if any(_entry_record(k,actual[k])!=_entry_record(k,after[k])for k in changed):raise AssertionError('serialized entries differ')
    if companion_hashes!={p.name:sha(p)for p in companions}:raise AssertionError('companion JSON leaf records changed')
    snapshot=output.parent/'catalog_after_literal_gauges.json'
    if snapshot.exists():raise ValueError('after snapshot already exists')
    shutil.copy2(DEFAULT_MODULAR_CACHE,snapshot)
    report=dict(format='cryptoqubo.literal-gauge-catalog-publication.v1',status='six_independently_verified_gauge_gains_published',
        changes=changes,old_main_sha256=expected,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        companion_JSON_hashes=companion_hashes,main_and_maxQ2_comparison_TXT_regenerated=True,
        proof_sha256=sha(proof),candidate_report_sha256=sha(candidates),
        source_and_after_catalogs_archived=True,all_auxiliary_witness_metadata_rebuilt=True,
        new_moduli=0,new_variable_or_peak_coefficient_gains=0,
        physical_Ising_fields_couplers_or_graph_improved=False,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(output,report);print(json.dumps(report,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('candidates','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--expected-json-sha256',required=True);a=p.parse_args()
    run(a.candidates,a.proof,a.output,a.expected_json_sha256)
