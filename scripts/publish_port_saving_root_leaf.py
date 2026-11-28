"""Publish ONLY an independently proved counted-variable catalog improvement.

Archive the previous point, preserve every unrelated entry, preserve the
strict-maxQ2 and shared catalogs, and regenerate the readable main summary.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from sat_qubo.modular_qubo import qubo_energy


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def reviewed_point(entry,modulus=8192):
    """Finite reviewed envelopes, not automatic admission of new widths."""
    count=int(entry[0])+int(entry[1]);cap={8192:{39:52,40:34,41:27},4096:{35:12}}.get(modulus,{}).get(count)
    if cap is None or entry[4] or entry[7] or max(map(abs,entry[6]))>cap:
        raise ValueError('reviewed finite dyadic zero-auxiliary point required')
    return count


def run(proof,output,expected_json_sha256):
    data=json.loads(proof.read_text())
    modulus=data.get('case',{}).get('modulus')
    if (data['format']!='cryptoqubo.independent-port-only-leaf.v1'
            or data['status']!='complete_integer_leaf_independently_verified'
            or modulus not in (4096,8192)
            or not (data.get('all_unit_pairs_and_full_residue_interfaces_verified') or
                modulus==8192 and data.get('all4096unit_pairs_and_full_residue_interfaces_verified'))
            or not data['all_COPY_and_offset_ports_counted']):raise ValueError('independent complete integer/interface proof required')
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('main catalog changed since reviewed snapshot')
    before=load_modular_cache();key=(modulus,1,False);new=data['legacy_entry'];old=before[key]
    count=reviewed_point(new,modulus)
    if cache_entry_score(new)>=cache_entry_score(old):
        raise ValueError('verified lexicographic catalog improvement required')
    covered=set()
    for lw,rw,ow in new[5]:
        if ow:raise ValueError('unexpected output port')
        bits=tuple(lw>>i&1 for i in range(new[0]))+tuple(rw>>i&1 for i in range(new[1]))
        x=sum(v*b for v,b in zip(new[2],bits[:new[0]]))%modulus
        y=sum(v*b for v,b in zip(new[3],bits[new[0]:]))%modulus
        if qubo_energy(new[6],bits)!=0 or x*y%modulus!=1:raise ValueError('cached witness failed scalar replay')
        covered.add((x,y))
    if covered!={(x,pow(x,-1,modulus)) for x in range(1,modulus,2)}:raise ValueError('incomplete cached unit-pair set')
    companions=[ROOT/'sat_qubo/data'/name for name in ('qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')]
    companion_hashes={p.name:sha(p) for p in companions}
    archive=output.parent/'catalog_before_port_saving';archive.mkdir(parents=True,exist_ok=True)
    for p in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=archive/p.name
        if target.exists() and sha(target)!=sha(p):raise ValueError('refusing to overwrite a different catalog backup')
        if not target.exists():shutil.copy2(p,target)
    updated=dict(before);updated[key]=new;reject_inefficient_entries(updated)
    after_snapshot=output.parent/'catalog_after_port_saving.json'
    if after_snapshot.exists():raise ValueError('use a fresh promotion directory; immutable after-snapshot already exists')
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('concurrent catalog edit; aborting write')
    save_modular_cache(DEFAULT_MODULAR_CACHE,updated)
    shutil.copy2(DEFAULT_MODULAR_CACHE,after_snapshot)
    # Its JSON leaf records stay identical, but its text inventory also
    # compares missing maxQ2 leaves against the NEW production frontier.
    refresh_inventory(companions[0],DEFAULT_MODULAR_CACHE)
    after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if {k:v for k,v in before.items() if k!=key}!={k:v for k,v in after.items() if k!=key}:
        raise AssertionError('unrelated catalog entry changed')
    if cache_entry_score(after[key])!=cache_entry_score(new):raise AssertionError('serialized score changed')
    if companion_hashes!={p.name:sha(p) for p in companions}:raise AssertionError('companion catalogs changed')
    result=dict(format='cryptoqubo.port-only-catalog-promotion.v1',status='verified_port_catalog_gain_published',
        proof=proof.as_posix(),proof_sha256=sha(proof),old_score=cache_entry_score(old),new_score=cache_entry_score(after[key]),
        old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        catalog_entries=len(after),all_unrelated_entries_preserved=True,companion_catalog_hashes=companion_hashes,
        strict_maxQ2_catalog_unchanged=True,shared_catalog_unchanged=True,readable_summary_regenerated=True,
        previous_primary_point_archived=archive.as_posix(),
        modulus=modulus,immutable_after_snapshot=after_snapshot.as_posix(),immutable_after_snapshot_sha256=sha(after_snapshot),
        counted_variables=count,
        coefficient_tradeoff_not_hidden=max(map(abs,new[6]))>max(map(abs,old[6])),
        previous_point_variables=int(old[0])+int(old[1]),previous_point_maxQ=max(map(abs,old[6])),
        lower_coefficient42_port_alternative_archived=((archive.as_posix() if int(old[0])+int(old[1])==42 else
            (ROOT/'research_results/compact_campaign_20261001/round694/catalog_before_port_saving').as_posix()) if modulus==8192 else None),
        uniform_linear_compiler_proved=False,
        goal_status='active')
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--expected-json-sha256',required=True);a=p.parse_args();run(a.proof,a.output,a.expected_json_sha256)
