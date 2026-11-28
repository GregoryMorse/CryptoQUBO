"""Record independently audited paired-chart gains without a compiler claim."""
from pathlib import Path
import hashlib
import json
import re
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    audit=json.loads((D/'round632/audit.json').read_text())
    resources=list(audit['resources'])
    for number in range(614,633):
        paths=[p for p in (D/f'round{number}',D/f'round{number}_controls') if (p/'campaign_summary.json').exists()]
        if len(paths)!=1:raise ValueError('missing local terminal producer output')
        summary=json.loads((paths[0]/'campaign_summary.json').read_text())
        expected_failure=number in (629,630,631)
        if (summary['status']!=('complete_with_failed_jobs' if expected_failure else 'complete') or summary['unstarted_jobs']
                or any(j['returncode']!=(1 if expected_failure else 0) or not (paths[0]/(j['name']+'.log')).is_file() for j in summary['jobs'])):
            raise ValueError('producer nonterminal, unsuccessful, or its logs were not retrieved')
        if number==632:
            if (int(summary['limits']['memory.max'])>8*2**30 or summary['limits']['memory.swap.max']!='0'
                    or len(summary['affinity'])>2 or any(int(line.split()[1]) for line in summary['final_memory_events'].splitlines())):
                raise ValueError('final audit resource safeguard failed')
            resources.append(dict(round=number,hard=int(summary['limits']['memory.max']),
                aggregate_caps=sum(map(int,summary['concurrent_owned_memory_caps'].values())),
                peak=summary['peak_cgroup_bytes'],available=summary['minimum_system_available_bytes']))
    main=load_modular_cache();reject_inefficient_entries(main)
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (DEFAULT_MODULAR_CACHE,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json',
         ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')}
    if hashes[DEFAULT_MODULAR_CACHE.name]!=audit['main_sha256']:raise ValueError('main catalog changed after the independent audit')
    before=load_modular_cache(D/'round608/published_main_after_p61.json')
    if set(main)!=set(before) or {k for k in main if main[k]!=before[k]}!={(p,1,False) for p in (53,71,73,79)}:
        raise ValueError('unexpected catalog additions, losses or unrelated changes')
    final_log=(D/'round628/final_native_catalog_pivot_exact_kernel_and_forcing_regressions.log').read_text()
    match=re.search(r'(\d+) passed',final_log)
    if not match:raise ValueError('final native test count missing')
    references={53:('round626/prime53_proof.json','round626/promotion53.json',[150,118,70,60]),
                71:('round624/prime71_proof.json','round624/promotion71.json',[3916,2678,828]),
                73:('round617/prime73_proof.json','round617/promotion.json',[1470,735]),
                79:('round628/prime79_proof.json','round628/promotion79.json',[5331,2107])}
    published={}
    for p,(proof_path,promotion_path,trajectory) in references.items():
        proof=json.loads((D/proof_path).read_text());entry=main[p,1,False]
        if tuple(proof['after_score'])!=cache_entry_score(entry) or proof['legacy_entry']!=json.loads(json.dumps(entry)):
            raise ValueError('published entry differs from fresh proof')
        published[str(p)]=dict(before=cache_entry_score(before[p,1,False]),after=cache_entry_score(entry),
            coefficient_trajectory=trajectory,variables=entry[0]+entry[1],auxiliaries=len(entry[7]),
            raw_zeros=len(entry[5]),all_unit_pairs=p-1,metrics=proof['metrics'],
            proof=proof_path,promotion=promotion_path,assignments_each_integer_order=1<<(entry[0]+entry[1]),
            independent_coordinate_orders=2,global_variable_or_coefficient_optimality_NOT_claimed=True)
    next_priority=(
        'Use the new actual chart-specific integer incumbents, not the old min-Hamming or single-release faces. '
        'p53 now60: round623/prime53.json retains the LP chart and round625/prime53.json its improved60 incumbent; '
        'safe identical-decoder/selected-zero rebase can target the remaining gap to the numeric~45.47 chart. '
        'p71 now828: round623/prime71.json has an integer vector ON the better chart, so blend and small incumbent '
        'moves are now legitimate; the older2678 vector in round619 was OFF that chart and only a reference. '
        'p79 now2107: round627/box79.json has a new complete integer chart; original selected chart was~2711.5, '
        'three-pair finite-face/primal screen found an alternate~2106.33. Future paired pivots must use the updated '
        'source snapshot, preserve complementary coverage, finite E>=0 released rows, and actual LP deadlines. '
        'Reference-only saturated-kernel attempts that timed out are not infeasibility. '
        'Do not confuse these finite prime coefficient gains with the unresolved dyadic6r-C compiler. '
        'That still needs a repeatable state-retirement/carry invariant, controlled COPY activation and assembled '
        'coefficients; existing anchored exact exclusions and ANY112 checkpoints remain reusable. '
        'Never use.80; costly work only.78/.111 with explicit current snapshots and hard combined resource caps.')
    report=dict(format='cryptoqubo.paired-transversal-catalog-progress.v1',date='2026-10-23',goal_status='active',
        immediately_previous_goal_turn_classification='no progress: clarified the finite-versus-uniform compiler distinction only',
        classification='progress: four independently verified catalog coefficient gains, exact no-op diagnosis, LP budget/formulation repairs, and safe new-chart integer recovery',
        catalog_improvements=4,publication_steps=7,new_moduli=0,main_catalog_entries=len(main),
        catalog_sha256=hashes,published=published,
        preserved_prior59and61=audit['preserved_prior59and61'],
        exact_diagnosis=dict(single_zero_releases_exactly_forced=200,moduli=[53,71,79],
            proof='round622_controls/complement_census.json',independent_replay='round624/complement_replay.json',
            reason='Remaining complementary zero pairs span the spin space, forcing all Ising fields to zero.',
            pair_release_feasibility_or_general_radix_infeasibility_NOT_implied=True),
        search_repairs=dict(time_limit_without_LP_solution_is_not_a_decision=True,
            same_LP_resumed_to_query_deadline=True,known_feasible_source_face_initialized_once=True,
            release_uses_finite_required_E_ge0_not_vacuous_infinite_RHS=True,
            primal_simplex_for_face_relaxation_dual_for_new_constraints=True,
            p79_previous39_releases_all_unfinished=True,
            p79_new_three_pair_probe_one_restored_alternate_chart_sound=True),
        integer_recovery=dict(full_kernel_saturation_independently_verified=True,
            reference_only_does_not_insert_off_chart_incumbent_into_kernel_or_mixtures=True,
            numeric_points_not_catalog_entries=True,all_integer_candidates_exactly_rechecked=True),
        verification=dict(independent_full_chain_and_resource_audit='round632/audit.json',
            native_final_regressions_passed=int(match.group(1)),local_regressions_passed=40,local_solver_skips=5,
            all_unrelated_entries_preserved=True,strict_and_shared_runtime_formulas_unchanged=True,
            main_JSON_TXT_and_strict_inventory_refreshed_and_independently_compared=True),
        retained_and_corrected_failures=dict(
            round629='Absolute/relative source-path presentation comparison; resolved identity checked before normalization.',
            round630='Assignment-count metadata read from wrong audit envelope; now checked against physical port count using the reversed-order oracle.',
            round631='Native DEFAULT companion catalogs are stale snapshots; all companions are now explicit authoritative hash-checked frozen inputs. Full local and native proof chains rerun.'),
        dyadic_frontier={str(m):cache_entry_score(main[m,1,False]) for m in (128,256,512,1024,2048,4096,8192)},
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        no_new_range_interface_embedding_or_QPU_success_claim=True,
        resources=dict(server='157.181.172.78',forbidden_server_used=False,batches=19,
            all_producers_terminal_and_all_logs_and_outputs_retrieved=True,latest_owned_running_campaigns=0,
            maximum_CPU_affinity=6,maximum_hard_cap_bytes=max(r['hard'] for r in resources),
            maximum_simultaneous_owned_caps=max(r['aggregate_caps'] for r in resources),
            peak_sampled_RAM=max(r['peak'] for r in resources),
            minimum_host_available_RAM=min(r['available'] for r in resources),no_campaign_swap=True,no_memory_events=True),
        next_priority=next_priority)
    atomic_json(D/'round614_632_progress.json',report)
    lines=['VERIFIED PAIRED-CHART CATALOG GAINS -- 2026-10-23',
        'Goal remains active; no uniform linear/sparse/maxQ2 dyadic compiler has been proved.']
    for p,row in published.items():
        lines.append(f"p={p},k=1:vars={row['variables']},aux=0,maxQ {row['before'][2]} -> {row['after'][2]},NNZ {row['before'][4]} -> {row['after'][4]},L1 {row['before'][5]} -> {row['after'][5]};all {row['all_unit_pairs']} inverse pairs audited in two exact full-cube orders.")
    lines.extend(['Main JSON/TXT updated; strict formulas unchanged and strict TXT inventory refreshed.',
        'Exact200 single-release no-op certificates: complementary zero equations force zero Ising fields.',
        'Whole complementary pairs, finite E>=0 released rows, resumed LP budgets and new-chart integer recovery produced these gains.',
        'Native final regressions:'+match.group(1)+'passed;local40passed5solver-skips.',
        'All19batches terminal/results local;.78only,max6CPUs,16GiBhard cap,zero campaign swap. Diagnosed629path,630count-field and631stale-server-cache failures retained and corrected by632.',
        f"Peak sampled RAM={report['resources']['peak_sampled_RAM']}bytes.",next_priority])
    text='\n'.join(lines)+'\n'
    with (D/'round614_632_progress.txt').open('w',encoding='utf-8',newline='\n') as stream:stream.write(text)
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',latest_research_progress_artifact='round614_632_progress.json',
        latest_independent_proof_replay='round632/audit.json',latest_catalog_promotion='round628/promotion79.json',
        current_main_JSON_SHA256=hashes[DEFAULT_MODULAR_CACHE.name],latest_owned_running_campaigns=0,
        paired_transversal_closeout=dict(report='round614_632_progress.json',catalog_improvements=4,
            all_jobs_terminal_and_results_local=True,uniform_linear_compiler_proved=False),next_priority_after632=next_priority)
    atomic_json(path,ledger);print(dict(gains={p:r['after'] for p,r in published.items()},goal='active'),flush=True)
    return report


if __name__=='__main__':run()
