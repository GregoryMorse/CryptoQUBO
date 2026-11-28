"""Publish reviewed unchanged-radix prime gains after fresh local integer audit.

Independently replayed reports are required,but are not trusted as flags:
the publisher re-evaluates each entire native cube before touching the cache.
All old points are archived;unrelated and companion JSON entries are preserved.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_entry(entry):
    if len(entry)!=8:raise ValueError('complete legacy entry required')
    def plain(value):
        if isinstance(value,set):return sorted(plain(v)for v in value)
        if isinstance(value,(list,tuple)):return [plain(v)for v in value]
        if isinstance(value,dict):return {k:plain(v)for k,v in value.items()}
        return value
    result=plain(entry);result[5]=sorted(result[5]);return result


def reviewed_gain(data,old,expected_source_sha):
    m=data.get('modulus');limits={53:(16,47),59:(18,98),61:(18,36)}
    if (data.get('format')!='cryptoqubo.independent-conditioned-prime-gain.v1'
            or data.get('status')!='complete_integer_prime_leaf_independently_verified'
            or m not in limits or data.get('source_catalog_sha256')!=expected_source_sha
            or canonical_entry(data['original_entry'])!=canonical_entry(old)
            or not data.get('all_actual_zero_minterms_rebuilt')or not data.get('both_full_residue_interfaces_recomputed')
            or not data.get('unchanged_disjoint_radices')or data.get('auxiliary_bits')!=0):
        raise ValueError('source-bound independently verified reviewed prime gain required')
    entry=data['legacy_entry'];n=int(entry[0])+int(entry[1]);q=entry[6]
    if (n!=limits[m][0]or entry[4]or entry[7]or max(map(abs,q))>limits[m][1]
            or entry[2:5]!=data['original_entry'][2:5]or any(type(v)is not int for v in q)):
        raise ValueError('unchanged finite disjoint radices and exact zero-auxiliary coefficients required')
    for name in('source_direct_integer_audit','direct_integer_audit','reversed_integer_audit'):
        audit=data[name]
        if audit['status']!='verified'or not audit['integer_arithmetic']or audit['assignments']!=1<<n:
            raise ValueError('three complete integer audit records required')
    key,fresh,audit=verified_streaming_entry(dict(status='sat',mode='product',modulus=m,target=1,
        auxiliary_bits=0,left_basis=entry[2],right_basis=entry[3],coefficients=q))
    audit.update(integer_arithmetic=True,assignments=1<<n)
    if (key!=(m,1,False)or audit['covered_semantics']!=m-1 or canonical_entry(fresh)!=canonical_entry(entry)
            or cache_entry_score(fresh)>=cache_entry_score(old)):
        raise ValueError('fresh complete cube,all actual zero minterms,and strict score improvement required')
    return key,fresh,audit


def run(proofs,output,expected_json_sha256):
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('catalog changed since reviewed snapshot')
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);updated=dict(before);changes=[];seen=set()
    for path in proofs:
        data=json.loads(path.read_text());m=data.get('modulus');key=(m,1,False)
        if key in seen or key not in before:raise ValueError('distinct existing reviewed prime keys required')
        seen.add(key);key,new,audit=reviewed_gain(data,before[key],expected_json_sha256);updated[key]=new
        changes.append(dict(modulus=m,variables=int(new[0])+int(new[1]),auxiliaries=0,
            proof=path.as_posix(),proof_sha256=sha(path),old_score=cache_entry_score(before[key]),
            new_score=cache_entry_score(new),publisher_integer_assignments=audit['assignments'],
            metrics=data['metrics'],fixed_radix_global_optimality_NOT_claimed=True))
    if not changes:raise ValueError('at least one actual gain required')
    reject_inefficient_entries(updated)
    companions=[ROOT/'sat_qubo/data'/name for name in('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    hashes={p.name:sha(p)for p in companions};archive=output.parent/'catalog_before_conditioned_prime_polish'
    after_snapshot=output.parent/'catalog_after_conditioned_prime_polish.json'
    if after_snapshot.exists():raise ValueError('immutable after-snapshot exists;use a fresh promotion directory')
    archive.mkdir(parents=True,exist_ok=True)
    for path in(DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists()and sha(target)!=sha(path):raise ValueError('refusing to replace a different archived catalog')
        if not target.exists():shutil.copy2(path,target)
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('concurrent catalog edit;aborting')
    save_modular_cache(DEFAULT_MODULAR_CACHE,updated);shutil.copy2(DEFAULT_MODULAR_CACHE,after_snapshot)
    refresh_inventory(companions[0],DEFAULT_MODULAR_CACHE);after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if ({k:canonical_entry(v)for k,v in before.items()if k not in seen}
            !={k:canonical_entry(v)for k,v in after.items()if k not in seen}):
        raise AssertionError('unrelated catalog entries changed')
    if hashes!={p.name:sha(p)for p in companions}:raise AssertionError('companion catalog JSON changed')
    for key in seen:
        if canonical_entry(after[key])!=canonical_entry(updated[key]):raise AssertionError('promoted serialization differs')
    report=dict(format='cryptoqubo.conditioned-prime-batch-promotion.v1',status='verified_prime_catalog_gains_published',
        changes=changes,old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        immutable_after_snapshot=after_snapshot.as_posix(),previous_points_archived=archive.as_posix(),
        catalog_entries=len(after),all_unrelated_entries_preserved=True,companion_json_hashes=hashes,
        readable_main_and_maxQ2_comparison_summaries_regenerated=True,
        variable_counts_radices_and_zero_auxiliary_property_unchanged=True,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(output,report);print(json.dumps(report,indent=2));return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--proofs',type=Path,nargs='+',required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--expected-json-sha256',required=True)
    a=p.parse_args();run(a.proofs,a.output,a.expected_json_sha256)
