"""Record two verified catalog gains and the scoped collective-face advance."""
from pathlib import Path
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_maxq2_cache import render_text,production_prime_power_frontier
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.verify_positive_zero_face_release import verify
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    main=load_modular_cache();before=load_modular_cache(D/'round628/catalog_after79.json');reject_inefficient_entries(main)
    if set(main)!=set(before) or {k for k in main if main[k]!=before[k]}!={(53,1,False),(67,1,False)}:
        raise ValueError('unrelated catalog entry changed')
    published={}
    for p in (53,67):
        proof=json.loads((D/f'round638/prime{p}_proof.json').read_text())
        old_proof=json.loads((D/f'round636/prime{p}_proof.json').read_text())
        if proof!=old_proof or proof['legacy_entry']!=json.loads(json.dumps(main[p,1,False])):
            raise ValueError('fresh native and locally published exact proofs differ')
        published[str(p)]=dict(before=cache_entry_score(before[p,1,False]),after=cache_entry_score(main[p,1,False]),
            variables=main[p,1,False][0]+main[p,1,False][1],auxiliaries=len(main[p,1,False][7]),
            raw_zero_words=len(main[p,1,False][5]),all_unit_pairs=p-1,proof=f'round638/prime{p}_proof.json',
            promotion=f'round636/promotion{p}.json',global_optimality_NOT_claimed=True)
    if load_modular_cache(D/'round638/catalog_after67.json')!=main:raise ValueError('current main differs from final native staged snapshot')
    strict=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json';shared=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    prior=json.loads((D/'round614_632_progress.json').read_text())
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (DEFAULT_MODULAR_CACHE,strict,shared)}
    if any(hashes[p.name]!=prior['catalog_sha256'][p.name] for p in (strict,shared)):
        raise ValueError('strict/shared formulas changed')
    payload=json.loads(strict.read_text());provenance={(r['modulus'],1,False):r['source'] for r in payload['entries']}
    if strict.with_suffix('.txt').read_text()!=render_text(load_modular_cache(strict),provenance,production_prime_power_frontier()):
        raise ValueError('strict inventory does not reflect current coefficients')
    face=json.loads((D/'round636/dyadic8192_face_proof.json').read_text())
    release=json.loads((D/'round637/collective8192.json').read_text())
    checked=verify(release,face);native=json.loads((D/'round638/collective_direction_proof.json').read_text())
    for key,value in checked.items():
        if native[key]!=value:raise ValueError('native and independent local collective direction replays differ')
    if checked['released_antipodal_pairs']!=8 or face['independent_replay']['exactly_redundant']!=256:
        raise ValueError('collective/single-pair face census differs from reported result')
    resources=[]
    for number in range(633,639):
        directory=D/f'round{number}';summary=json.loads((directory/'campaign_summary.json').read_text())
        if summary['unstarted_jobs'] or any(not (directory/(j['name']+'.log')).is_file() for j in summary['jobs']):
            raise ValueError('producer incomplete or logs missing locally')
        if number==634:
            logs='\n'.join(p.read_text() for p in directory.glob('*.log'))
            if summary['status']!='complete_with_failed_jobs' or [j['returncode'] for j in summary['jobs']]!=[0,1] or 'FileNotFoundError' not in logs:
                raise ValueError('diagnosed missing-input failure differs')
        elif summary['status']!='complete' or any(j['returncode'] for j in summary['jobs']):raise ValueError('producer failed or is not terminal')
        hard=int(summary['limits']['memory.max']);aggregate=sum(map(int,summary['concurrent_owned_memory_caps'].values()))
        if (hard>16*2**30 or aggregate>269818425344//2 or len(summary['affinity'])>6
                or summary['limits']['memory.swap.max']!='0' or any(int(s.split()[1]) for s in summary['final_memory_events'].splitlines())):
            raise ValueError('resource safeguards failed')
        resources.append(dict(round=number,hard=hard,aggregate=aggregate,peak=summary['peak_cgroup_bytes'],
            available=summary['minimum_system_available_bytes']))
    log=(D/'round638/final_native_recovery_face_positive_direction_and_catalog_tests.log').read_text()
    match=re.search(r'(\d+) passed',log)
    if not match:raise ValueError('final native regression count missing')
    next_priority=(
        'Actual8192 source has256 antipodal zero pairs but even quadratic rank124: EVERY single-pair release '
        'is exactly redundant. Do not transfer the prime single-pair pivot unchanged. '
        'Use the exact8-pair positive collective direction in round637/collective8192.json, independently replayed '
        'in638. Its16 affected unit prefixes are precisely y=+/-53 mod128 within the1024-prefix domain. '
        'First attempt a cheap solver-free scalar face pivot: for each affected prefix enumerate only left-only '
        'radix-bit aliases (right signed-binary prefix fixed), calculate the first positive crossing Eold/(-D) '
        'among valid aliases with D<0. If all missing prefixes share a first rational crossing, construct the '
        'integer-scaled Eold+t*D and run the entire semantic cube/high-orbit/COPY/offset proof. '
        'If crossings disagree, the LINE fails, not the whole collective block. Then optimize zero-chart-null '
        'directions or test conditional swaps among equal-weight left-only states on this block, with real '
        'feasibility first and full-cube checks. No new leaf follows from positivity on old zeros alone. '
        'Prime53 now50,67now115;71stays828 and79stays2107. No global variable/coefficient optimum or uniform '
        'dyadic6r-C compiler proved. Keep all authoritative inputs explicit; native DEFAULT caches are stale. '
        'Never.80;only.78/.111,strict combined RAM/CPU and no-swap safeguards.')
    report=dict(format='cryptoqubo.collective-zero-face-progress.v1',date='2026-10-23',goal_status='active',
        previous_goal_turn_classification='progress: four published prime coefficient gains and exact single-zero no-op diagnosis',
        classification='progress: p53 Q60->50 and p67 Q128->115 published; exact actual8192 pair-release obstruction; constructive8-pair positive old-chart direction',
        catalog_improvements=2,new_moduli=0,main_catalog_entries=len(main),catalog_sha256=hashes,published=published,
        preserved_prior_prime_gains={str(p):cache_entry_score(main[p,1,False]) for p in (59,61,71,73,79)},
        dyadic_zero_face=dict(width=25,source_zero_words=512,antipodal_pairs=256,even_feature_columns=301,
            exact_even_rank=124,exact_relation_rank=132,every_single_pair_release_exactly_redundant=True,
            fresh_source_cube_assignments=1<<25,source_and_dependency_proof='round636/dyadic8192_face_proof.json'),
        collective_direction=dict(initial_positive_pair_support=64,found_positive_pair_support=8,
            arithmetic_signature=checked['arithmetic_release_signature'],proof='round638/collective_direction_proof.json',
            exact_quadratic_interpolator_on_old_zero_chart=True,global_minimum_support_NOT_proved=True,
            full_cube_soundness_NOT_established=True,alternate_semantic_witnesses_NOT_established=True,
            NOT_a_new_QUBO_or_catalog_entry=True),
        unresolved=dict(p71_lattice_and_smaller_boxes_no_gain_within_budget=True,p79_six_pair_screen_no_gain=True,
            timeouts_NOT_infeasibility=True,uniform_linear_sparse_maxQ2_compiler_proved=False),
        verification=dict(native_regressions_passed=int(match.group(1)),local_passed=46,local_solver_skips=5,
            exact_catalog_cube_replays_two_coordinate_orders=True,all_unrelated_entries_preserved=True,
            strict_and_shared_formulas_unchanged=True,main_and_strict_TXT_refreshed=True),
        diagnosed_failure=dict(round634='Frozen source proof absent on server; controls passed. File transferred and every declared input preflighted before635, whose full source audit passed.'),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all_six_batches_terminal_and_logs_retrieved=True,
            maximum_CPU_affinity=6,maximum_hard_cap=max(r['hard'] for r in resources),
            maximum_simultaneous_owned_caps=max(r['aggregate'] for r in resources),peak_sampled_RAM=max(r['peak'] for r in resources),
            minimum_host_available_RAM=min(r['available'] for r in resources),no_campaign_swap=True,no_memory_events=True),
        next_priority=next_priority)
    atomic_json(D/'round633_638_progress.json',report)
    lines=['VERIFIED CATALOG AND COLLECTIVE-FACE PROGRESS -- 2026-10-23',
        'p53:k1,16vars,0aux,maxQ60->50,NNZ135->133,L12617->2539.',
        'p67:k1,18vars,0aux,maxQ128->115,NNZ167->170,L17136->6593.',
        'Both published after native and local independent full integer cube and all-unit-pair checks.',
        '8192:all256individual antipodal-pair releases exactly redundant;even-feature rank124,132exact dependencies.',
        'Found exact positive old-zero-chart direction on8pairs instead of64;affected prefixes y=+/-53mod128.',
        'This is NOT a new8192leaf:global positivity and alternate zero witnesses remain unproved.',
        f"Native final tests:{match.group(1)}passed;local46passed5solver-skips.",
        'All6batches terminal/results local;.78only,max6CPUs,16GiBhard cap,zero swap;634missing-input failure retained/corrected.',
        next_priority]
    with (D/'round633_638_progress.txt').open('w',encoding='utf-8',newline='\n') as stream:stream.write('\n'.join(lines)+'\n')
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',latest_research_progress_artifact='round633_638_progress.json',
        latest_independent_proof_replay='round638/collective_direction_proof.json',latest_catalog_promotion='round636/promotion67.json',
        latest_owned_running_campaigns=0,current_main_JSON_SHA256=hashes[DEFAULT_MODULAR_CACHE.name],
        collective_face_closeout=dict(report='round633_638_progress.json',catalog_improvements=2,
            all_jobs_terminal_and_results_local=True,uniform_linear_compiler_proved=False),next_priority_after638=next_priority)
    atomic_json(path,ledger);print(dict(published=published,positive_release_pairs=8,goal='active'),flush=True)
    return report


if __name__=='__main__':run()
