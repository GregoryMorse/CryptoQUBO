"""Promote two finite proof-chain dyadic leaves,never an unverified flag.

Fresh independent integer polynomial/complete zero-set replays are performed
before writing. All previous points and an immutable after-snapshot are
archived. Keep ordinary compactness rules and all companion JSON unchanged.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import run as replay_first
from scripts.verify_composed_frontier_chain import run as replay_second
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries,admitted_finite_frontier_entry
from scripts.generate_qubo_mod_maxq2_cache import refresh_inventory
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory_only_change(before,after):
    """Only production/covered/missing census fields may change,not records."""
    if {k:v for k,v in before.items()if k!='coverage_ledger'}!={k:v for k,v in after.items()if k!='coverage_ledger'}:
        return False
    allowed={'production_prime_power_k1_relations','covered_moduli','missing_moduli'}
    return({k:v for k,v in before.get('coverage_ledger',{}).items()if k not in allowed}
           =={k:v for k,v in after.get('coverage_ledger',{}).items()if k not in allowed})


def entry_from_proved_leaf(leaf,audit):
    m=leaf['modulus'];limits={16384:(47,19),32768:(57,22)}
    if(m not in limits or audit['status']not in('verified_exact_integer_composition','verified_exact_integer_two_level_composition')
            or leaf['auxiliary_bits']or leaf.get('left_offset')or leaf.get('right_offset')
            or audit['modulus']!=m or audit['variables']!=limits[m][0]or audit['maxQ']>limits[m][1]
            or leaf['existing_variables']!=audit['variables']or audit['auxiliaries']
            or audit['parent_penalty_multiplier']!=1):raise ValueError('reviewed exact zero-auxiliary finite quality point required')
    L=tuple(leaf['left_basis']);R=tuple(leaf['right_basis']);n=len(L)+len(R);q=leaf['coefficients']
    words=leaf['verification']['all_zero_words']
    expected=audit.get('covered_unit_inverse_pairs',audit.get('unit_inverse_pairs'))
    if(n!=audit['variables']or len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in(*L,*R,*q))
            or len(set(words))!=audit['actual_raw_zeroes']or expected!=m//2):
        raise ValueError('complete integer formula and all actual raw zeroes required')
    mask=(1<<len(L))-1;zeroes=tuple(sorted((w&mask,w>>len(L),0)for w in words))
    entry=(len(L),len(R),L,R,(),zeroes,list(q),[]);key=(m,1,False)
    if not admitted_finite_frontier_entry(key,entry):raise ValueError('entry is outside its explicit finite envelope')
    return key,entry


def run(base,output,expected_json_sha256):
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('main catalog changed since reviewed snapshot')
    after_snapshot=output.parent/'catalog_after_composed_frontier.json'
    if after_snapshot.exists():raise ValueError('immutable after-snapshot exists;use a fresh promotion directory')
    ref=base/'round810/proof39Q18_optimal.json';ca=base/'round848/root845.json';cb=base/'round848/root847.json'
    pa=base/'round849/proof16384_47a.json';pb=base/'round849/proof16384_47b.json'
    nextcarry=base/'round855/root_a853.json';nextproof=base/'round856/proof32768_57.json'
    audits=[replay_first(ref,cb,pb,output.parent/'publisher_replay16384.json'),
            replay_second(ref,ca,pa,nextcarry,nextproof,output.parent/'publisher_replay32768.json')]
    before=load_modular_cache(DEFAULT_MODULAR_CACHE);updated=dict(before);changes=[];keys=set()
    for path,audit in zip((pb,nextproof),audits):
        built=json.loads(path.read_text())
        if audit['proof_sha256']!=sha(path):raise ValueError('proof changed after fresh replay')
        key,entry=entry_from_proved_leaf(built['disjoint_leaf'],audit);keys.add(key)
        if key in before and cache_entry_score(entry)>=cache_entry_score(before[key]):raise ValueError('not a strict catalog gain')
        updated[key]=entry;changes.append(dict(modulus=key[0],target=1,variables=audit['variables'],auxiliaries=0,
            maxQ=audit['maxQ'],NNZ=audit['NNZ'],L1=audit['L1'],proof=path.as_posix(),proof_sha256=sha(path),
            new_score=cache_entry_score(entry),old_score=cache_entry_score(before[key])if key in before else None,
            complete_raw_zeroes=len(entry[5]),unit_inverse_pairs=key[0]//2,all_other_gcd_classes_NOT_claimed=True))
    reject_inefficient_entries(updated)
    companions=[p for p in DEFAULT_MODULAR_CACHE.parent.glob('qubo_mod_n_eq_k*.json')if p!=DEFAULT_MODULAR_CACHE]
    hashes={p.name:sha(p)for p in companions};strict=DEFAULT_MODULAR_CACHE.with_name('qubo_mod_n_eq_k_maxQ2.json')
    strict_before=json.loads(strict.read_text());archive=output.parent/'catalog_before_composed_frontier';archive.mkdir(parents=True,exist_ok=True)
    atomic_json(output.parent/'publication_plan.json',dict(old_main_sha256=expected_json_sha256,companion_JSON_hashes=hashes))
    for path in(DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt'),strict,strict.with_suffix('.txt')):
        target=archive/path.name
        if target.exists()and sha(target)!=sha(path):raise ValueError('refusing to overwrite a different catalog archive')
        if not target.exists():shutil.copy2(path,target)
    if sha(DEFAULT_MODULAR_CACHE)!=expected_json_sha256:raise ValueError('concurrent main catalog change;aborting')
    save_modular_cache(DEFAULT_MODULAR_CACHE,updated);shutil.copy2(DEFAULT_MODULAR_CACHE,after_snapshot)
    refresh_inventory(DEFAULT_MODULAR_CACHE.with_name('qubo_mod_n_eq_k_maxQ2.json'),DEFAULT_MODULAR_CACHE)
    after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    if({k:canonical_entry(v)for k,v in before.items()if k not in keys}
            !={k:canonical_entry(v)for k,v in after.items()if k not in keys}):raise AssertionError('unrelated catalog entries changed')
    if any(hashes[p.name]!=sha(p)for p in companions if p!=strict):raise AssertionError('unrelated companion JSON changed')
    if not inventory_only_change(strict_before,json.loads(strict.read_text())):raise AssertionError('maxQ2 verified records or non-inventory metadata changed')
    if any(canonical_entry(after[k])!=canonical_entry(updated[k])for k in keys):raise AssertionError('promoted serialization changed formula')
    report=dict(format='cryptoqubo.finite-composed-dyadic-frontier-promotion.v1',status='two_verified_finite_dyadic_catalog_entries_published',
        changes=changes,catalog_entries=len(after),old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        archive=archive.as_posix(),immutable_after_snapshot=after_snapshot.as_posix(),companion_JSON_before_hashes=hashes,
        maxQ2_inventory_sha256=sha(strict),maxQ2_encoding_records_unchanged=True,
        all_unrelated_entries_preserved=True,main_and_maxQ2_comparison_TXT_regenerated=True,
        general_density_limit_NOT_relaxed=True,strict_maxQ2_entries_NOT_added=True,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(output,report);print(json.dumps(report,indent=2),flush=True);return report


def finalize_written(base,output,expected_json_sha256,expected_maxq2_sha256):
    """Resume only the post-write audit after an inventory-equality assertion.

    The original strict inventory is reconstructed from the OLD main census
    and accepted ONLY if its complete byte hash matches the recorded original.
    Neither the main catalog nor any encoding is regenerated or rolled back.
    """
    archive=output.parent/'catalog_before_composed_frontier';snapshot=output.parent/'catalog_after_composed_frontier.json'
    original=archive/DEFAULT_MODULAR_CACHE.name
    if(sha(original)!=expected_json_sha256 or sha(snapshot)!=sha(DEFAULT_MODULAR_CACHE)or output.exists()):
        raise ValueError('immutable source archive/after snapshot required;no concurrent catalog edit allowed')
    before=load_modular_cache(original);after=load_modular_cache(DEFAULT_MODULAR_CACHE)
    strict=DEFAULT_MODULAR_CACHE.with_name('qubo_mod_n_eq_k_maxQ2.json');now=json.loads(strict.read_text())
    old=json.loads(json.dumps(now));covered=sorted(int(e['modulus'])for e in old['entries'])
    frontier=sorted(m for m,k,square in before if k==1 and not square)
    old['coverage_ledger'].update(production_prime_power_k1_relations=frontier,covered_moduli=covered,
        missing_moduli=sorted(set(frontier)-set(covered)))
    encoded=(json.dumps(old,indent=2)+'\n').encode()
    if hashlib.sha256(encoded).hexdigest()!=expected_maxq2_sha256 or not inventory_only_change(old,now):
        raise ValueError('complete original strict inventory hash or exact record preservation failed')
    old_strict=archive/strict.name
    if old_strict.exists()and sha(old_strict)!=expected_maxq2_sha256 and old_strict.read_bytes().replace(b'\r\n',b'\n')!=encoded:
        raise ValueError('different strict archive already exists')
    if not old_strict.exists()or sha(old_strict)!=expected_maxq2_sha256:
        # Preserve the original LF BYTES,not platform-dependent JSON output.
        # An existing archive is normalized only when its complete byte
        # content matches this same proven preimage modulo CRLF expansion.
        temporary=old_strict.with_suffix('.json.tmp');temporary.write_bytes(encoded);temporary.replace(old_strict)
    if sha(old_strict)!=expected_maxq2_sha256:raise ValueError('archived original strict bytes differ')
    ref=base/'round810/proof39Q18_optimal.json';ca=base/'round848/root845.json';cb=base/'round848/root847.json'
    pa=base/'round849/proof16384_47a.json';pb=base/'round849/proof16384_47b.json';carry=base/'round855/root_a853.json';proof=base/'round856/proof32768_57.json'
    audits=[replay_first(ref,cb,pb,output.parent/'publisher_replay16384.json'),
        replay_second(ref,ca,pa,carry,proof,output.parent/'publisher_replay32768.json')]
    keys=set();changes=[]
    for path,audit in zip((pb,proof),audits):
        key,entry=entry_from_proved_leaf(json.loads(path.read_text())['disjoint_leaf'],audit);keys.add(key)
        if key not in after or canonical_entry(after[key])!=canonical_entry(entry):raise ValueError('actual published formula differs from freshly verified proof')
        changes.append(dict(modulus=key[0],target=1,variables=audit['variables'],auxiliaries=0,maxQ=audit['maxQ'],NNZ=audit['NNZ'],L1=audit['L1'],
            proof=path.as_posix(),proof_sha256=sha(path),new_score=cache_entry_score(entry),old_score=cache_entry_score(before[key])if key in before else None,
            complete_raw_zeroes=len(entry[5]),unit_inverse_pairs=key[0]//2,all_other_gcd_classes_NOT_claimed=True))
    if({k:canonical_entry(v)for k,v in before.items()if k not in keys}!={k:canonical_entry(v)for k,v in after.items()if k not in keys}):
        raise ValueError('unrelated main catalog entries changed')
    reject_inefficient_entries(after)
    report=dict(format='cryptoqubo.finite-composed-dyadic-frontier-promotion.v1',status='two_verified_finite_dyadic_catalog_entries_published',
        changes=changes,catalog_entries=len(after),old_main_sha256=expected_json_sha256,new_main_sha256=sha(DEFAULT_MODULAR_CACHE),
        archive=archive.as_posix(),immutable_after_snapshot=snapshot.as_posix(),
        old_maxQ2_inventory_sha256=expected_maxq2_sha256,new_maxQ2_inventory_sha256=sha(strict),
        exact_original_strict_JSON_hash_reconstructed_and_archived=True,maxQ2_encoding_records_unchanged=True,
        only_maxQ2_production_coverage_inventory_changed=True,all_unrelated_main_entries_preserved=True,
        main_and_maxQ2_comparison_TXT_regenerated=True,general_density_limit_NOT_relaxed=True,
        strict_maxQ2_entries_NOT_added=True,uniform_linear_compiler_proved=False,goal_status='active',
        resumed_after_overstrict_inventory_hash_check=True)
    atomic_json(output,report);print(json.dumps(report,indent=2),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--expected-json-sha256',required=True)
    p.add_argument('--finalize-written',action='store_true');p.add_argument('--expected-maxq2-sha256');a=p.parse_args()
    if a.finalize_written:
        if not a.expected_maxq2_sha256:p.error('finalizing requires the recorded original strict inventory hash')
        finalize_written(a.base,a.output,a.expected_json_sha256,a.expected_maxq2_sha256)
    else:run(a.base,a.output,a.expected_json_sha256)
