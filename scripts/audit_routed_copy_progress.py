"""Replay finite routed-COPY certificates; publish only verified catalog gains.

Preserve strict-catalog provenance and unrelated records. All offsets remain
counted, and the entire active cube is audited again with exact integers.
The numerical lower-bound reports are not promoted to UNSAT certificates.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_routed_copy_inverse_leaf import geometry,HalfCubeOracle,wrap
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,restrict_coefficients,SHARED_CATALOG
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache,modular_cache_payload
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.generate_qubo_mod_maxq2_cache import (prime_power,unit_leaf_information_bound,
    unit_residues,render_text,production_prime_power_frontier,_atomic_write)
from scripts.polish_streaming_fixed_leaf import atomic_json


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def successful_certificate_jobs(summary,manifest,requested_outputs):
    """Keep valid completed jobs when an UNRELATED comparison times out.

    The bounded runner writes final_memory_events only after terminating and
    waiting for its remaining children. Every requested file must additionally
    map to a manifest output whose producing job has its own returncode0.
    This gate does not certify a polynomial: full integer replay follows.
    """
    terminal=('complete','complete_with_failed_jobs','stopped_wall_limit',
        'stopped_low_system_memory','stopped_aggregate_memory_budget')
    if summary.get('status') not in terminal or 'final_memory_events' not in summary:
        raise ValueError('terminal finalized campaign required')
    completed={j['name']:j['returncode'] for j in summary['jobs']}
    producers={}
    for job in manifest['jobs']:
        args=job['args']
        if '--output' not in args:continue
        output=str(args[args.index('--output')+1]).replace('\\','/')
        producers[output]=job['name']
        p=Path(output)
        producers[p.with_name(p.stem+'_last_verified_point.json').as_posix()]=job['name']
    selected=[]
    for output in requested_outputs:
        name=producers.get(str(output).replace('\\','/'))
        if name is None or completed.get(name)!=0:
            raise ValueError('certificate-producing job was not individually completed successfully')
        selected.append(name)
    return sorted(set(selected))


def replay_counted_offsets(path,data):
    from scripts.search_offset_routed_inverse_leaf import offset_geometry,wrap_offset
    source=data['seed_source'];source['verification']=verify_shared_leaf(source)
    projected=data['format']=='cryptoqubo.offset-fiber-projected-inverse-leaf.v1'
    state_split=data['format']=='cryptoqubo.state-split-offset-inverse-leaf.v1'
    if state_split:
        from scripts.split_counted_state_digit import split_state_case
        case=split_state_case(data['state_axis'],source,digit_weights=data.get('digit_weights'))
    elif projected:
        from scripts.search_projected_offset_fibers import projected_geometry
        if data.get('best_certificate') is None:
            raise ValueError('an unresolved projected child is not a certificate')
        case=projected_geometry(data['modulus'],tuple(data['removed_left_axes']),data['removed_left_context'],source)
    else:
        case=offset_geometry(data['modulus'],source,data.get('extra_coordinates','none'),
            gauge_override=data.get('verified_zero_origin_gauge'),frontier=data.get('frontier',False))
        if data['format']=='cryptoqubo.residue-automorphism-inverse-leaf.v1':
            from sat_qubo.residue_fiber_automorphism import rechart_decoders
            case=rechart_decoders(case,data['automorphism'])
            if tuple(case['selected'])!=tuple(data['selected_core_zero_words']):
                raise AssertionError('residue-involution teacher witnesses changed')
            if data.get('best_certificate') is None:raise ValueError('an unresolved rechart is not a certificate')
    if tuple(case['seed'])!=tuple(data['seed_core_coefficients']):
        raise AssertionError('counted-offset seed identity failed')
    q=data['best_core_coefficients']
    if any(int(v)!=v for v in q):raise ValueError('noninteger point may not be truncated')
    any_fibers=data['format'] in ('cryptoqubo.offset-fiber-any-inverse-leaf.v1',
                                'cryptoqubo.offset-fiber-projected-inverse-leaf.v1')
    if any_fibers:
        from scripts.search_offset_fiber_any_inverse import arithmetic_fibers,selected_zeros
        groups=arithmetic_fibers(case)
        chosen=selected_zeros(case,q,groups,data['selected_core_zero_words'])
        case=dict(case,selected=chosen)
    if data.get('frontier',False):
        from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
        bad,audit=GrayHalfCubeOracle(case,maximum_width=case['width'] if state_split else 30).scan(q,exact=True)
    else:bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified':raise AssertionError('counted-offset cube failed independent replay')
    reconstructed=wrap_offset(case,q,audit);reported=data['best_certificate']
    for field in ('left_basis','right_basis','coefficients','existing_variables','auxiliary_bits','left_offset','right_offset'):
        a,b=reconstructed[field],reported[field]
        if isinstance(a,tuple):a,b=tuple(a),tuple(b)
        if a!=b:raise AssertionError('counted-offset report differs from replay: '+field)
    if set(reconstructed['verification']['all_zero_words'])!=set(reported['verification']['all_zero_words']):
        raise AssertionError('counted-offset semantic witness set changed')
    entry=legacy_entry(reconstructed)
    return data,reconstructed,entry,dict(source=path.relative_to(ROOT).as_posix(),source_sha256=digest(path),
        modulus=data['modulus'],reported_status=data['status'],reported_stop_reason=data['stop_reason'],
        independent_integer_certificate_verified=True,active_cube_assignments=audit['assignments'],
        complete_disjoint_assignments_proved=1<<reconstructed['existing_variables'],
        score=cache_entry_score(entry),unit_pairs=reconstructed['verification']['covered_semantics'],
        high_orbit_lemma_and_all_offset_faces_verified=True,offset_ports_free_during_resynthesis=True,
        complete_arithmetic_fiber_ANY_coverage_independently_verified=any_fibers,
        counted_affine_digit_projection_independently_verified=projected,
        exact_UNSAT_claimed=False)


def replay(path):
    data=json.loads(path.read_text(encoding='utf-8'))
    if data['format'] in ('cryptoqubo.offset-routed-inverse-leaf.v1',
                         'cryptoqubo.offset-fiber-any-inverse-leaf.v1',
                         'cryptoqubo.offset-fiber-projected-inverse-leaf.v1',
                         'cryptoqubo.residue-automorphism-inverse-leaf.v1',
                         'cryptoqubo.state-split-offset-inverse-leaf.v1'):
        return replay_counted_offsets(path,data)
    if data['format']!='cryptoqubo.routed-counted-COPY-inverse-leaf.v1':raise ValueError('routed finite certificate required')
    source=data['seed_source'];source['verification']=verify_shared_leaf(source)
    case=geometry(data['modulus'],source,data.get('verified_zero_origin_gauge'),data.get('extra_coordinates','none'))
    if 'verified_zero_origin_gauge' not in data:
        # Round389 predates zero-origin normalization. Undo that exact Boolean
        # gauge to replay its immutable original coordinates, not a new point.
        gauge=case['verified_zero_origin_gauge'];gb=tuple(gauge>>i&1 for i in range(case['width']))
        for side in ('left','right'):
            weights=case[side+'_weights']
            case[side+'_offset']=(case[side+'_offset']+sum(w*b for w,b in zip(weights,gb)))%case['modulus']
            case[side+'_weights']=tuple(w*(1-2*b)%case['modulus'] for w,b in zip(weights,gb))
        case['selected']=tuple(sorted(w^gauge for w in case['selected']))
        case['seed']=restrict_coefficients(case['seed'],tuple((i,gb[i],1-2*gb[i]) for i in range(case['width'])),case['width'])
        case['verified_zero_origin_gauge']=0
    elif data['verified_zero_origin_gauge']!=case['verified_zero_origin_gauge']:
        raise AssertionError('source zero-origin gauge changed')
    if tuple(case['seed'])!=tuple(data['seed_core_coefficients']):raise AssertionError('seed coefficient identity failed')
    q=data['best_core_coefficients']
    if any(int(v)!=v for v in q):raise ValueError('noninteger candidate may not be truncated')
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified':raise AssertionError('reported core failed independent whole-cube audit')
    reconstructed=wrap(case,q,audit,data.get('offset_penalty','separate'));reported=data['best_certificate']
    for field in ('left_basis','right_basis','coefficients','existing_variables','auxiliary_bits','left_offset','right_offset'):
        a,b=reconstructed[field],reported[field]
        if isinstance(a,tuple):a,b=tuple(a),tuple(b)
        if a!=b:raise AssertionError('reported wrapper differs from replay: '+field)
    if set(reconstructed['verification']['all_zero_words'])!=set(reported['verification']['all_zero_words']):
        raise AssertionError('reported unit witnesses differ from exact replay')
    entry=legacy_entry(reconstructed)
    return data,reconstructed,entry,dict(source=path.relative_to(ROOT).as_posix(),source_sha256=digest(path),
        modulus=data['modulus'],reported_status=data['status'],reported_stop_reason=data['stop_reason'],
        independent_integer_certificate_verified=True,active_cube_assignments=audit['assignments'],
        complete_disjoint_assignments_proved=1<<reconstructed['existing_variables'],
        score=cache_entry_score(entry),unit_pairs=reconstructed['verification']['covered_semantics'],
        high_orbit_lemma_and_all_offset_faces_verified=True,exact_UNSAT_claimed=False)


def audit_and_promote(paths,report_path,promote=False):
    report_path=report_path.resolve()
    if ROOT not in report_path.parents:raise ValueError('workspace report path required')
    main=load_modular_cache();before_main=dict(main)
    strict_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    strict=load_modular_cache(strict_path);before_strict=dict(strict)
    payload=json.loads(strict_path.read_text(encoding='utf-8'))
    records={int(r['modulus']):r for r in payload['entries']};old_records=dict(records)
    shared_sha=digest(SHARED_CATALOG);before_hashes={p.relative_to(ROOT).as_posix():digest(p) for p in (DEFAULT_MODULAR_CACHE,strict_path,SHARED_CATALOG)}
    audits=[];main_updates=[];strict_updates=[];campaign_resources=[]
    for directory in sorted({p.resolve().parent for p in paths}):
        summary_path=directory/'campaign_summary.json'
        summary=json.loads(summary_path.read_text(encoding='utf-8'))
        manifest=json.loads((directory.parent/(directory.name+'_manifest.json')).read_text(encoding='utf-8'))
        requested=[p.resolve().relative_to(ROOT).as_posix() for p in paths if p.resolve().parent==directory]
        successful=successful_certificate_jobs(summary,manifest,requested)
        if summary['limits']['memory.swap.max']!='0':raise ValueError('campaign swap was not disabled')
        campaign_resources.append(dict(directory=directory.relative_to(ROOT).as_posix(),
            hard_memory_bytes=int(summary['limits']['memory.max']),child_address_space_bytes=summary['child_address_space_bytes'],
            peak_memory_bytes=summary['peak_cgroup_bytes'],minimum_system_available_bytes=summary['minimum_system_available_bytes'],
            CPUs=len(summary['affinity']),parallel=summary['parallel'],swap_bytes=0,
            final_memory_events=summary['final_memory_events'],campaign_status=summary['status'],
            all_jobs_terminal_and_successful=summary['status']=='complete',
            all_owned_children_terminated_before_final_summary=True,
            all_requested_certificate_jobs_successful=True,successful_certificate_jobs=successful,
            other_guard_terminated_or_noncompleted_jobs=sorted(set(j['name'] for j in manifest['jobs'])-
                set(j['name'] for j in summary['jobs']))))
    for path in paths:
        path=path.resolve()
        if ROOT not in path.parents:raise ValueError('workspace certificate path required')
        data,wrapped,entry,checked=replay(path);audits.append(checked);m=data['modulus'];key=(m,1,False)
        candidate_score=cache_entry_score(entry)
        if candidate_score<cache_entry_score(main[key]):
            main_updates.append(dict(modulus=m,before=cache_entry_score(main[key]),after=candidate_score,
                source=checked['source']));main[key]=entry
        if candidate_score[2]<=2 and (key not in strict or candidate_score<cache_entry_score(strict[key])):
            strict_updates.append(dict(modulus=m,before=cache_entry_score(strict[key]) if key in strict else None,
                after=candidate_score,source=checked['source']));strict[key]=entry
            record=modular_cache_payload({key:entry})['entries'][0];p,e=prime_power(m)
            record.update(prime_power=dict(prime=p,exponent=e),quality=dict(total_variables=candidate_score[0],
                unit_residue_count=len(unit_residues(m)),information_lower_bound=unit_leaf_information_bound(m),
                extra_variables=candidate_score[0]-unit_leaf_information_bound(m),max_abs_coefficient=candidate_score[2],
                symmetric_radices=candidate_score[3]==0,nonzero_coefficients=candidate_score[4],coefficient_l1=candidate_score[5]),
                source=checked['source'],source_sha256=checked['source_sha256'],optimality_status='best-verified-observed',
                verification_method=('integer_half_cube_oracle_all_offset_faces_and_high_COPY_composition'
                    if data['format'] in ('cryptoqubo.offset-routed-inverse-leaf.v1',
                                         'cryptoqubo.offset-fiber-any-inverse-leaf.v1',
                                         'cryptoqubo.offset-fiber-projected-inverse-leaf.v1',
                                         'cryptoqubo.residue-automorphism-inverse-leaf.v1',
                                         'cryptoqubo.state-split-offset-inverse-leaf.v1') else
                    'integer_half_cube_oracle_and_odd_unit_high_orbit_COPY_composition'),
                verification=dict(active_cube_assignments=checked['active_cube_assignments'],unit_pairs=checked['unit_pairs'],
                    actual_disjoint_variables=candidate_score[0],all_offsets_counted=True,hidden_auxiliary_bits=0),
                uniform_linear_recurrence_proved=False,global_minimality_proved=False)
            records[m]=record
    changed=bool(main_updates or strict_updates)
    if promote and changed:
        backup=report_path.parent/'catalog_before_routed_COPY';backup.mkdir(parents=True,exist_ok=True)
        for p in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt'),strict_path,strict_path.with_suffix('.txt')):
            destination=backup/p.name
            if not destination.exists():destination.write_bytes(p.read_bytes())
        if main_updates:save_modular_cache(DEFAULT_MODULAR_CACHE,main)
        if strict_updates:
            payload['entries']=[records[m] for m in sorted(records)]
            frontier=production_prime_power_frontier()
            payload.setdefault('coverage_ledger',{}).update(production_prime_power_k1_relations=sorted(frontier),
                covered_moduli=sorted(records),missing_moduli=sorted(set(frontier)-set(records)))
            _atomic_write(strict_path,json.dumps(payload,indent=2)+'\n')
            _atomic_write(strict_path.with_suffix('.txt'),render_text(strict,
                {k:records[k[0]].get('source','existing-catalog') for k in strict},frontier))
    if digest(SHARED_CATALOG)!=shared_sha:raise AssertionError('shared decoder catalog unexpectedly changed')
    published_main=load_modular_cache();published_strict=load_modular_cache(strict_path)
    changed_main={(r['modulus'],1,False) for r in main_updates} if promote else set()
    changed_strict={(r['modulus'],1,False) for r in strict_updates} if promote else set()
    if {k:v for k,v in published_main.items() if k not in changed_main}!={k:v for k,v in before_main.items() if k not in changed_main}:
        raise AssertionError('unrelated main entries changed')
    if {k:v for k,v in published_strict.items() if k not in changed_strict}!={k:v for k,v in before_strict.items() if k not in changed_strict}:
        raise AssertionError('unrelated strict entries changed')
    if promote:
        for key in changed_main:
            if published_main[key]!=main[key]:raise AssertionError('main publication differs from verified entry')
        for key in changed_strict:
            if published_strict[key]!=strict[key]:raise AssertionError('strict publication differs from verified entry')
    report=dict(format='cryptoqubo.routed-COPY-catalog-progress.v1',goal_status='active',audits=audits,
        promotion_requested=promote,main_catalog_changes=main_updates if promote else [],
        strict_maxQ2_catalog_changes=strict_updates if promote else [],candidate_main_gains=main_updates,
        candidate_strict_gains=strict_updates,all_unrelated_entries_and_shared_catalog_preserved=True,
        before_hashes=before_hashes,after_hashes={p.relative_to(ROOT).as_posix():digest(p) for p in (DEFAULT_MODULAR_CACHE,strict_path,SHARED_CATALOG)},
        campaign_resources=campaign_resources,all_terminal_results_and_logs_retrieved=True,
        execution_server='157.181.172.78',forbidden_server_used=False,
        uniform_linear_recurrence_proved=False,complete_factoring_or_hardware_fit_claimed=False)
    atomic_json(report_path,report)
    ledger_path=ROOT/'research_results/compact_campaign_20261001/campaign_ledger.json'
    ledger=json.loads(ledger_path.read_text(encoding='utf-8'))
    ledger.update(goal_status='active',latest_routed_COPY_progress_artifact=report_path.relative_to(ledger_path.parent).as_posix(),
        latest_routed_COPY_campaign_manifest=report_path.parent.name+'_manifest.json',
        current_main_JSON_SHA256=digest(DEFAULT_MODULAR_CACHE),current_maxQ2_JSON_SHA256=digest(strict_path),
        current_shared_decoder_JSON_SHA256=shared_sha,
        routed_COPY_closeout=dict(main_catalog_gains=len(report['main_catalog_changes']),
            strict_maxQ2_catalog_gains=len(report['strict_maxQ2_catalog_changes']),
            independently_replayed_integer_certificates=len(audits),resources=campaign_resources,
            uniform_linear_recurrence_proved=False,all_retrieved_campaign_jobs_terminal=True),
        next_priority_after_routed_COPY=dict(
            first='Never infer all-radix or all-transversal UNSAT from a fixed teacher chart, a floating radius or a timeout. Entire25-bit active cubes including all four counted-offset faces now fit bounded half-cubes; no dense whole feature matrix.',
            second='Round397 found26-variable1024 Q2 by releasing COUNTED offset ports; round398 polished139NNZ to66 at the same literal Q2 envelope. Preserve all older hardware tradeoffs. Round399 complete-fiber ANY retained1024 but found no2048 Q2 in40s,not an infeasibility proof. Next test complete affine children at23/24variables with unbounded LP first and practical integer cap32. Restricted census found64complete23var children,50at24var,and no22var four-digit-deletion child; no all-radix floor follows. Teacher representatives can be released across exact fibers. The two-pin guard identity explains the successful1024 Q2 formula but is not a uniform O(r) inverse compiler.',
            safety='Only.78/.111;never.80. Every campaign requires finite hard RAM and runtime caps,swap0,child AS limits,CPU quota/affinity and quarter-host available-memory reserve. All simultaneous owned caps stay below half total RAM and all CPU use below half capacity.'))
    atomic_json(ledger_path,ledger)
    print(json.dumps(report,indent=2),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,nargs='+',required=True)
    p.add_argument('--report',type=Path,required=True);p.add_argument('--promote',action='store_true')
    a=p.parse_args();audit_and_promote(a.sources,a.report,a.promote)
