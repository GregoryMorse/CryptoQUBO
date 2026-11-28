"""Record two verified catalog gains and the exact limits of the new rule."""
from pathlib import Path
import hashlib
import json
import re
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    audit=json.loads((D/'round612/audit.json').read_text())
    terminal=json.loads((D/'round613/campaign_summary.json').read_text())
    if terminal['status']!='complete' or any(j['returncode'] for j in terminal['jobs']):raise ValueError('final native regressions did not pass')
    final_log='\n'.join(p.read_text() for p in (D/'round613').glob('*.log'))
    match=re.search(r'(\d+) passed',final_log)
    if not match:raise ValueError('final native pytest count missing')
    main=load_modular_cache();before=load_modular_cache(D/'round602/catalog_before_p59/qubo_mod_n_eq_k.json')
    reject_inefficient_entries(main)
    changed={k for k in main if main[k]!=before.get(k)}
    if set(main)!=set(before) or changed!={(59,1,False),(61,1,False)}:raise ValueError('unrelated main certificate changed')
    expected={59:(18,0,99,0,170,6060,9),61:(18,0,37,1,168,2456,9)}
    for p,value in expected.items():
        if cache_entry_score(main[p,1,False])!=value:raise ValueError('published quality differs from independent proof')
    strict_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    if load_modular_cache(strict_path)!=load_modular_cache(D/'round610/catalog_before_metadata_repair/qubo_mod_n_eq_k_maxQ2.json'):
        raise ValueError('strict formula changed during metadata repair')
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (DEFAULT_MODULAR_CACHE,strict_path,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')}
    if hashes[DEFAULT_MODULAR_CACHE.name]!=audit['main_sha256'] or hashes[strict_path.name]!=audit['strict_sha256']:
        raise ValueError('publication hashes differ from final independent replay')
    if hashes['qubo_mod_n_eq_k_shared_decoders.json']!='c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f':
        raise ValueError('shared runtime mutated')
    resources=list(audit['resources'])
    for number in (612,613):
        summary=json.loads((D/f'round{number}/campaign_summary.json').read_text())
        if 'final_memory_events' not in summary or summary['unstarted_jobs']:raise ValueError('final producer not terminal')
        if (int(summary['limits']['memory.max'])>12*2**30 or summary['limits']['memory.swap.max']!='0'
                or len(summary['affinity'])>6 or sum(map(int,summary['concurrent_owned_memory_caps'].values()))>269818425344//2):
            raise ValueError('final producer resource safeguard failed')
        if any(int(line.split()[1]) for line in summary['final_memory_events'].splitlines()):raise ValueError('memory event requires review')
        resources.append(dict(round=number,peak=summary['peak_cgroup_bytes'],hard=int(summary['limits']['memory.max']),
            available=summary['minimum_system_available_bytes'],aggregate_caps=sum(map(int,summary['concurrent_owned_memory_caps'].values()))))
    charts=[]
    for p in (61,67,73):
        for chart in (0,1):
            data=json.loads((D/f'round604/prime{p}chart{chart}.json').read_text())
            charts.append(dict(prime=p,chart=chart,numeric_fixed_chart_bound=data['numeric_continuous_bound'],
                source_Q=data['baseline_score'][0],integer_recovered=p==61 and chart==1))
    next_priority=(
        'Exploit complementary-source ZERO CHARTS, not further polishing of the old inconsistent min-Hamming chart. '
        'For67 use round604/prime67chart1.json (~89.61 LP) and round606/prime67.json exact violated114 point/cuts; '
        'for73 use round604/prime73chart0.json (~349.71 LP) and round606/prime73.json. '
        'The original integer polynomials still annihilate these selected source zeros, so they seed an exact zero lattice. '
        'Use existing embedding_integer_kernel_basis (<=211columns,<=128rows), reduce_integer_rows, Babai and '
        'small basis-coordinate integer_lattice_repair, under external cgroup/RLIMIT/wall caps. '
        'Both dimensions fit the existing LLL embedding guard, unlike the25-core8192 case. '
        'Require every proposed integer vector to annihilate selected zeros exactly and pass full semantic cube/all fibers; '
        'preserve positive points before audits. Target maxQ<128 at67 and<1470 at73. '
        'Do not repeat the504 exactly excluded anchored uniform8192 tables, or infer O(r) from the new prime coefficient gains. '
        'The powers-of-two family still needs a genuinely new bounded boundary-state/retirement invariant; '
        'all existing ANY112 cuts and unresolved points remain available. '
        'Use explicit up-to-date snapshots: native DEFAULT caches are stale. '
        'Strict regeneration now imports/replays the pinned26-port1024/32-port2048 proofs and rechecks incumbent candidates; '
        'do not restore the old dropping behavior. .80 remains forbidden; safeguard combined RAM and CPU limits.')
    report=dict(format='cryptoqubo.transversal-catalog-gains-progress.v1',date='2026-10-23',goal_status='active',
        classification='progress: published p59 Q120->99 and p61 Q74->37, transferred complement-consistent source-zero rule, repaired strict-catalog regeneration',
        catalog_improvements=2,new_moduli=0,main_catalog_entries=len(main),catalog_sha256=hashes,
        published={str(p):dict(before=cache_entry_score(before[p,1,False]),after=cache_entry_score(main[p,1,False]),
            variables=18,auxiliaries=0,raw_zeros=len(main[p,1,False][5]),all_unit_pairs=p-1,
            proof=f'round{602 if p==59 else 607}/prime{p}_proof.json',
            promotion=f'round{602 if p==59 else 607}/promotion.json') for p in (59,61)},
        structural_finding=dict(
            decoder_condition='both radix sums0 modp; global bit complement decodes(-x,-y)',
            polynomial_condition='2*linear_i + sum incident quadratic coefficients=0 exactly for every coordinate',
            bad_default='independent min-Hamming representative choices can be inconsistent across semantic sign pairs',
            deterministic_candidate_rule='choose an already-zero representative once per sign pair and use its bitwise complement for the other',
            source_charts_at59_61_67_73=2,old_raw_zeros=[60,62,68,74],required_pairs=[58,60,66,72],
            new_p59_raw_zeros=58,new_p61_raw_zeros=60,
            no_claim_of_global_optimality_or_all_width_leaf_generator=True,
            no_SAT_or_ILP_needed_to_enumerate_these_existing_source_charts=True,
            separators_and_integer_coefficients_still_required_LP_and_integer_recovery=True),
        transferred_chart_measurements=charts,
        unresolved=dict(prime67_integer114_failed_exact_semantic_cube=True,prime73_no_integer_incumbent_in_75seconds=True,
            arbitrary_other_chart_infeasibility_NOT_claimed=True),
        frontier8192=dict(variables=42,maxQ=16,NNZ=188,unchanged=True,uniform_linear_compiler_proved=False),
        anchored_retirement=dict(new_exact_obstructions=504,all_seven_anchors_and72tables_each_exactly_rejected=True,
            independent_audit='round602/anchor_audit.json and round612/anchor_replay.json',general_reencoding_NOT_excluded=True),
        strict_generator_repair=dict(all22existing_formulas_and_raw_zero_lists_unchanged=True,
            importer='pinned finite source/core/high-orbit/COPY/offset replay, not trusted flags',
            known_frontiers_retained={1024:26,2048:32},all_incumbents_reverified_before_regeneration=True,
            no_entry_loss_or_quality_regression_allowed=True,noninteger_coefficients_rejected=True,
            inventory_includes8192_and_current_prime_Q_values=True,metadata_promotion='round610/promotion.json'),
        verification=dict(final_native_regressions_passed=int(match.group(1)),local_main_and_new_research_regressions_passed=33,
            local_solver_skips=2,local_strict_catalog_tests_passed=7,
            preexisting_strict_regeneration_and_stale_frontier_tests_repaired=True,
            documented_native_control609_stale_fixture_repaired_by611=True,
            documented_native612_missing_test_fixture_repaired_by613=True,
            independent_publication_and_resource_audit='round612/audit.json',all_unrelated_main_entries_preserved=True),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all19batches_terminal=True,
            all_outputs_and_logs_retrieved=True,latest_owned_running_campaigns=0,
            peak_sampled_RAM=max(r['peak'] for r in resources),maximum_hard_cap_bytes=12*2**30,
            maximum_simultaneous_owned_caps=max(r['aggregate_caps'] for r in resources),maximum_CPU_affinity=6,
            no_campaign_swap=True,no_memory_events=True,minimum_host_available_RAM=min(r['available'] for r in resources)),
        next_priority=next_priority)
    atomic_json(D/'round595_613_progress.json',report)
    summary=(
        'VERIFIED CATALOG GAINS, 2026-10-23\n'
        'p59, k=1: 18 variables, 0 aux, maxQ 120 -> 99, NNZ 171 -> 170, L1 6249 -> 6060; all 58 inverse pairs and 262144 words audited in two integer orders.\n'
        'p61, k=1: 18 variables, 0 aux, maxQ 74 -> 37, NNZ 171 -> 168, L1 5241 -> 2456; all 60 inverse pairs and 262144 words audited in two integer orders.\n'
        'Both published in main JSON/TXT;only these two entries changed. Archives and independent proofs preserved.\n'
        'Mechanism:complement-consistent SOURCE ZERO transversals;independent minimum-Hamming choices had forced unnecessary paired aliases.\n'
        'The old60/62raw-zero formulas shrink to58/60raw zeros,with full semantic coverage. The existing source-chart enumeration is solver-free;separator/integer recovery is not.\n'
        'Transfer61/67/73:two charts each. Best numeric bounds~23.35/89.61/349.71. Only61 has a recovered new integer formula;67/73 remain open.\n'
        'Seven anchored8192geometries:504uniform code tables exactly excluded,not all encodings.8192 remains42variables/Q16;no linear compiler proved.\n'
        'StrictmaxQ2regeneration repaired:26-port1024 and32-port2048 survive exact registered-proof replay. All22strict formulas unchanged;only coverage/TXT metadata refreshed.\n'
        f"Final native regressions:{match.group(1)}passed;local main/new tests33passed2solver-skips;local strict suite7passed. Two deployment-fixture failures were retained and corrected.\n"
        'All19bounded batches terminal/results local;.78only,max6CPUs,12GiBhard aggregate limit,peak sampledRAM<0.5GiB,no memory events or campaign swap.\n'
        'Next:evidence-backed LLL/exact-zero-lattice integer recovery on the NEW67/73charts,not old pinned min-Hamming charts.\n')
    (D/'round595_613_progress.txt').write_text(summary,encoding='utf-8')
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',latest_research_progress_artifact='round595_613_progress.json',
        latest_independent_proof_replay='round612/audit.json',latest_catalog_promotion='round607/promotion.json',
        latest_strict_catalog_metadata_repair='round610/promotion.json',latest_owned_running_campaigns=0,
        current_main_JSON_SHA256=hashes[DEFAULT_MODULAR_CACHE.name],current_maxQ2_JSON_SHA256=hashes[strict_path.name],
        complement_transversal_closeout=dict(report='round595_613_progress.json',main_catalog_improvements=2,
            all_jobs_terminal_and_results_local=True,uniform_linear_compiler_proved=False),next_priority_after613=next_priority)
    atomic_json(path,ledger);print(dict(gains=expected,goal='active',native_tests=int(match.group(1))),flush=True);return report


if __name__=='__main__':run()
