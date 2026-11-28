"""Publish one strict finite carry-leaf gain after a fresh independent replay.

Preserve every unrelated cache entry and companion JSON,archive prior bytes,
and regenerate the readable inventories. No supplied positive flag substitutes
for the complete integer proof-chain and physical-interface verification.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_composed_frontier_chain import run as replay
from scripts.publish_composed_dyadic_frontier import entry_from_proved_leaf
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(base,carry,proof,output,expected_json_sha256):
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('main catalog changed since source review')
    snapshot=output.parent/'catalog_after_carry_improvement.json'
    if snapshot.exists() or output.exists():raise ValueError('fresh immutable publication destination required')
    audit=replay(base/'round810/proof39Q18_optimal.json',base/'round848/root845.json',base/'round849/proof16384_47a.json',
        carry,proof,output.parent/'publisher_replay32768.json')
    if audit['proof_sha256']!=sha(proof):raise ValueError('source proof changed after replay')
    key,entry=entry_from_proved_leaf(json.loads(proof.read_text())['disjoint_leaf'],audit)
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);updated=dict(before)
    if key not in before or cache_entry_score(entry)>=cache_entry_score(before[key]):raise ValueError('strict existing-catalog improvement required')
    updated[key]=entry;reject_inefficient_entries(updated)
    companions=[p for p in DEFAULT_MODULAR_CACHE.parent.glob('qubo_mod_n_eq_k*.json') if p!=DEFAULT_MODULAR_CACHE]
    hashes={p.name:sha(p) for p in companions};archive=output.parent/'catalog_before_carry_improvement';archive.mkdir(parents=True,exist_ok=True)
    for path in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/path.name
        if target.exists():raise ValueError('refusing to overwrite an archived catalog')
        shutil.copy2(path,target)
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('concurrent main catalog edit')
    save_modular_cache(DEFAULT_MODULAR_CACHE,updated);shutil.copy2(DEFAULT_MODULAR_CACHE,snapshot)
    refresh_inventory(DEFAULT_MODULAR_CACHE.with_name('qubo_mod_n_eq_k_maxQ2.json'),DEFAULT_MODULAR_CACHE)
    after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if({k:canonical_entry(e) for k,e in before.items() if k!=key}!={k:canonical_entry(e) for k,e in after.items() if k!=key}
            or canonical_entry(after[key])!=canonical_entry(entry) or hashes!={p.name:sha(p) for p in companions}):
        raise AssertionError('catalog roundtrip or unrelated-entry/companion preservation failed')
    report=dict(format='cryptoqubo.proved-carry-catalog-improvement.v1',status='strict_verified_carry_catalog_improvement_published',
        changes=[dict(modulus=key[0],target=key[1],variables=audit['variables'],auxiliaries=0,
            maxQ=audit['maxQ'],NNZ=audit['NNZ'],L1=audit['L1'],old_score=cache_entry_score(before[key]),new_score=cache_entry_score(entry),
            carry=carry.as_posix(),proof=proof.as_posix(),proof_sha256=sha(proof),independent_audit=audit)],
        old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),catalog_entries=len(after),
        archive=archive.as_posix(),immutable_after_snapshot=snapshot.as_posix(),companion_JSON_unchanged=hashes,
        all_unrelated_entries_preserved=True,readable_main_and_maxQ2_summaries_regenerated=True,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(output,report);print(json.dumps(report,indent=2),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--carry',type=Path,required=True)
    p.add_argument('--proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--expected-json-sha256',required=True)
    a=p.parse_args();run(a.base,a.carry,a.proof,a.output,a.expected_json_sha256)
