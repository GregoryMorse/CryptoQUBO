"""Independently publish the finite4096 streamed coefficient improvements.

Keep shared and disjoint rankings separate, preserve unrelated records,
archive replaced files and verify full cube, binary decoder, COPY contraction,
all offset faces and exact full residue coverage before publication.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,verify_shared_leaf,metrics,
    canonicalize_free_high_binary_decoder,binary_unit_decoder_ports,compile_shared_inverse_leaf)
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.publish_contextual_dyadic_lifts import legacy_entry,shared_rank
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def promote(sources,report_path,*,dry_run=False):
    shared=json.loads(SHARED_CATALOG.read_text(encoding='utf-8'));cache=load_modular_cache()
    old_shared=next(e for e in shared['entries'] if e['modulus']==4096);old_main=cache[4096,1,False]
    unrelated_shared={e['modulus']:e for e in shared['entries'] if e['modulus']!=4096}
    unrelated_main={k:v for k,v in cache.items() if k!=(4096,1,False)}
    strict=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json';strict_hash=digest(strict)
    before_hashes={str(p.relative_to(ROOT)):digest(p) for p in (SHARED_CATALOG,DEFAULT_MODULAR_CACHE,strict)}
    candidates=[]
    for path in sources:
        path=path.resolve()
        if ROOT not in path.parents:raise ValueError('workspace campaign source required')
        data=json.loads(path.read_text(encoding='utf-8'))
        if data['format']=='cryptoqubo.streamed-shared-trace-polish.v1':candidate=data['best_certificate']
        elif data['format']=='cryptoqubo.promoted-core-counted-polish.v1':candidate=data['shared_leaf']
        else:raise ValueError('explicit finite streamed or counted-core polish required')
        if candidate['modulus']!=4096 or candidate['target']!=1 or candidate['variables']!=23 or candidate['auxiliary_bits']:
            raise ValueError('this promotion accepts only the finite23-port4096 chart')
        leaf=canonicalize_free_high_binary_decoder(candidate)
        leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
        if leaf['verification']['complete_cube_assignments']!=1<<23 or leaf['verification']['unit_pairs']!=2048:
            raise AssertionError('incomplete source cube or unit coverage')
        if len(binary_unit_decoder_ports(leaf))!=11:raise AssertionError('direct binary controller lost')
        copy=compile_copy_compositional_leaf(leaf);entry=legacy_entry(copy)
        if copy['existing_variables']!=36 or not copy['verification']['compositional_integer_proof']:
            raise AssertionError('COPY or affine-port accounting changed')
        leaf.update(source_variables=36,equivalent_disjoint_wrapper_variables=36,
            source_campaign=path.relative_to(ROOT).as_posix(),source_campaign_sha256=digest(path),
            source_variable_count_meaning='fully counted disjoint COPY and affine-offset wrapper',
            legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
            global_minimality_proved=False,primary_legacy_catalog_mutated=not dry_run)
        candidates.append((leaf,copy,entry))
    best_shared=min(candidates,key=lambda c:shared_rank(c[0]))
    best_main=min(candidates,key=lambda c:cache_entry_score(c[2]))
    shared_changed=shared_rank(best_shared[0])<shared_rank(old_shared)
    main_changed=cache_entry_score(best_main[2])<cache_entry_score(old_main)
    if dry_run:
        after={str(p.relative_to(ROOT)):digest(p) for p in (SHARED_CATALOG,DEFAULT_MODULAR_CACHE,strict)}
        if after!=before_hashes:raise AssertionError('read-only promotion audit changed a catalog')
        report=dict(format='cryptoqubo.verified4096-catalog-dryrun.v1',
            main_would_promote=main_changed,shared_would_promote=shared_changed,
            before_main_score=cache_entry_score(old_main),candidate_main_score=cache_entry_score(best_main[2]),
            before_shared_score=shared_rank(old_shared),candidate_shared_score=shared_rank(best_shared[0]),
            independently_verified_main_entry=best_main[2],independently_verified_disjoint_leaf=best_main[1],
            independently_verified_shared_leaf=best_shared[0],
            before_hashes=before_hashes,after_hashes=after,public_catalog_mutated=False,
            unit_pairs=2048,shared_cube_assignments=1<<23,disjoint_cube_assignments_proved=1<<36,
            strict_maxQ2_catalog_unchanged=True,uniform_linear_recurrence_proved=False)
        atomic_json(report_path,report);print({k:report[k] for k in (
            'main_would_promote','shared_would_promote','before_main_score','candidate_main_score',
            'before_shared_score','candidate_shared_score')},flush=True)
        return report
    backup=report_path.parent/'catalog_before_streamed4096';backup.mkdir(parents=True,exist_ok=True)
    for path in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'),DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
        target=backup/path.name
        if not target.exists():target.write_bytes(path.read_bytes())
    if shared_changed:
        shared['entries']=[best_shared[0] if e['modulus']==4096 else e for e in shared['entries']]
        shared.setdefault('subsequent_verified_promotions',[]).append(dict(modulus=4096,
            source=best_shared[0]['source_campaign'],source_sha256=best_shared[0]['source_campaign_sha256'],
            shared_variables=23,maxQ=best_shared[0]['metrics']['maxQ'],complete_cube_assignments=1<<23,
            unit_pairs=2048,direct_binary_decoder_preserved=True,extra_decoder_transport_variables=0,
            strict_maxQ2_catalog_mutated=False))
        atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if main_changed:
        cache[4096,1,False]=best_main[2];save_modular_cache(DEFAULT_MODULAR_CACHE,cache)
    if digest(strict)!=strict_hash:raise AssertionError('strict maxQ2 catalog was changed')
    published_shared=json.loads(SHARED_CATALOG.read_text(encoding='utf-8'));published_main=load_modular_cache()
    if {e['modulus']:e for e in published_shared['entries'] if e['modulus']!=4096}!=unrelated_shared:
        raise AssertionError('an unrelated shared entry changed')
    if {k:v for k,v in published_main.items() if k!=(4096,1,False)}!=unrelated_main:
        raise AssertionError('an unrelated main entry changed')
    loaded=compile_shared_inverse_leaf(4096);binary_unit_decoder_ports(loaded)
    if shared_rank(loaded)!=shared_rank(best_shared[0] if shared_changed else old_shared):
        raise AssertionError('public shared compiler differs from published point')
    for leaf,copy,entry in candidates:
        atomic_json(report_path.parent/(Path(leaf['source_campaign']).stem+'_copy_disjoint.json'),copy)
    report=dict(format='cryptoqubo.streamed4096-catalog-promotion.v1',shared_promoted=shared_changed,
        main_promoted=main_changed,before_shared_score=shared_rank(old_shared),after_shared_score=shared_rank(loaded),
        before_main_score=cache_entry_score(old_main),after_main_score=cache_entry_score(published_main[4096,1,False]),
        candidate_shared_scores=[shared_rank(c[0]) for c in candidates],
        candidate_main_scores=[cache_entry_score(c[2]) for c in candidates],
        new_shared_metrics=metrics(loaded),direct_binary_ports=11,extra_decoder_transport_variables=0,
        source_cube_assignments=1<<23,unit_pairs=2048,disjoint_cube_assignments_proved=1<<36,
        copy_and_four_offset_faces_coefficientwise_verified=True,strict_maxQ2_catalog_unchanged=True,
        all_unrelated_entries_unchanged=True,before_hashes=before_hashes,
        after_hashes={str(p.relative_to(ROOT)):digest(p) for p in (SHARED_CATALOG,DEFAULT_MODULAR_CACHE,strict)},
        global_coefficient_optimality_proved=False,uniform_linear_recurrence_proved=False,
        complete_factorization_or_embedding_count=False)
    if report_path.exists() and not(shared_changed or main_changed):
        report_path=report_path.with_name(report_path.stem+'_reverification.json')
    atomic_json(report_path,report);print(json.dumps(report,indent=2),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,nargs='+',required=True)
    p.add_argument('--report',type=Path,required=True);p.add_argument('--dry-run',action='store_true')
    a=p.parse_args();promote(a.sources,a.report,dry_run=a.dry_run)
